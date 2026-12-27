"""Select a local compiler, SDK and linker as one tested configuration."""
import json
import os
from pathlib import Path
import platform
import re
import subprocess as sp
import sys
import tempfile


def version_of(sdk, default=''):
    match = re.fullmatch(r'MacOSX([0-9]+(?:[.][0-9]+)*)[.]sdk', sdk.name)
    if match:
        return match[1]
    try:
        v = str(json.loads((sdk / 'SDKSettings.json').read_text())['Version'])
        if re.fullmatch(r'[0-9]+(?:[.][0-9]+)*', v):
            return v
    except (OSError, LookupError, ValueError, TypeError):
        pass
    return default if re.fullmatch(r'[0-9]+(?:[.][0-9]+)*', default) else '0'


def sdk_inventory(dirs, active=None, active_version='', host_major=26):
    """Expand symlinks before ranking. Prefer the newest SDK within the host OS major."""
    found = {}
    candidates = [active] if active else []
    for directory in dirs:
        if directory.is_dir():
            candidates.extend(sorted(directory.glob('MacOSX*.sdk')))
    for item in candidates:
        try:
            sdk = item.resolve(strict=True)
        except (OSError, RuntimeError):
            continue
        if sdk in found or not sdk.is_dir():
            continue
        if not all((sdk / 'usr/lib' / n).is_file() for n in ('libSystem.tbd', 'libc++.tbd')):
            continue
        found[sdk] = version_of(sdk, active_version if item == active else '')
    def rank(pair):
        n = tuple(map(int, pair[1].split('.')))
        return (n[0] > host_major, -n[0], -(n+(0,))[1], -(n+(0,0))[2])
    return sorted(found.items(), key=rank)


def discover():
    # Do not execute an ld from the user's activated environment or change xcode-select.
    base = Path('/Library/Developer/CommandLineTools')
    apps = sorted(Path('/Applications').glob('Xcode*.app'))
    devs = [('active', None), ('CLT', base)]
    devs.extend(('Xcode', app/'Contents/Developer') for app in apps)
    seen = set()
    tools = []
    sdk_dirs = [base/'SDKs']
    for label, developer in devs:
        if developer and not developer.is_dir():
            continue
        env = dict(os.environ)
        env.pop('SDKROOT', None)
        if developer:
            env['DEVELOPER_DIR'] = str(developer)
            sdk_dirs.extend([developer/'SDKs',
                             developer/'Platforms/MacOSX.platform/Developer/SDKs'])
        def query(*args):
            try:
                return sp.check_output(['/usr/bin/xcrun', '--sdk', 'macosx', *args],
                                       text=True, stderr=sp.PIPE, env=env, timeout=15).strip()
            except (sp.SubprocessError, OSError):
                return ''
        cc = Path(query('--find', 'clang++'))
        ld = Path(query('--find', 'ld'))
        active = Path(query('--show-sdk-path'))
        if active.is_absolute() and active.is_dir():
            sdk_dirs.append(active.parent)
        else:
            active = None
        if not cc.is_absolute() or not cc.is_file() or not os.access(cc,os.X_OK):
            continue
        if not ld.is_absolute() or not ld.is_file() or not os.access(ld, os.X_OK):
            ld = cc.with_name('ld')
        if not ld.is_file() or not os.access(ld,os.X_OK):
            continue
        key = (cc.resolve(),ld.resolve())
        if key in seen:
            continue
        seen.add(key)
        # Keep the clang++ basename. Resolving it to clang would change driver mode.
        tools.append((dict(compiler=str(cc), linker=str(ld), source=label,
                           developer=env.get('DEVELOPER_DIR','')), active, query('--show-sdk-version')))
    return tools, list(dict.fromkeys(sdk_dirs))


def choices():
    tools, roots = discover()
    major = platform.mac_ver()[0].split('.')[0]
    major = int(major) if major.isdigit() else 26
    configs = []
    for tool, active, version in tools:
        for sdk,v in sdk_inventory(roots, active, version, major):
            configs.append(dict(tool, sdk=str(sdk), version=v))
    def priority(c):
        num = tuple(map(int,c['version'].split('.')))
        return (num[0] > major, -num[0], -(num+(0,))[1], -(num+(0,0))[2])
    for base in sorted(configs, key=priority):
        cc, sdk = Path(base['compiler']), Path(base['sdk'])
        yield dict(base, headers='', strategy='sdk')
        for name, inc in [('sdk-libcxx', sdk/'usr/include/c++/v1'),
                          ('toolchain-libcxx', cc.parent.parent/'include/c++/v1')]:
            if (inc/'functional').is_file() and (inc/'vector').is_file():
                yield dict(base, headers=str(inc), strategy=name)


def args_for(flags, cfg):
    # Apply the same SDK to compile, wheel, and shared-library links.
    args = []
    i = 0
    while i < len(flags):
        a = flags[i]
        i += 1
        if a in ('-isysroot', '--sysroot', '-Wl,-syslibroot'):
            i += 1
        elif (a == '-Xlinker' and flags[i:i+2] == ['-syslibroot','-Xlinker']):
            i += 3
        elif a == '-march=native' or a.startswith(('-isysroot', '--sysroot=', '-stdlib=', '-Wl,-syslibroot,')):
            continue
        else:
            args.append('-dynamiclib' if a == '-shared' else a)
    if any(a.endswith(('.cc', '.cpp', '.cxx')) for a in args):
        if cfg['headers']:
            args += ['-nostdinc++', '-isystem', cfg['headers']]
        args += ['-include', 'functional', '-include', 'cstdlib', '-include', 'utility']
    if cfg.get('linker') and not any(a in args for a in ('-c','-S','-E','--version','-fsyntax-only')):
        args = ['-B' + str(Path(cfg['linker']).parent), '-Wl,-syslibroot,' + cfg['sdk']] + args
    return ['-isysroot', cfg['sdk'], '-stdlib=libc++', *args]


def environment(cfg):
    env = {'SDKROOT': cfg['sdk']}
    if cfg['developer']:
        env['DEVELOPER_DIR'] = cfg['developer']
    return env


def invoke(argv):
    cfg = json.loads(argv[0])
    os.environ.update(environment(cfg))
    cc = cfg['compiler']
    if cfg.get('linker'):
        os.environ['PATH'] = os.pathsep.join((str(Path(cfg['linker']).parent),
                                               str(Path(cc).parent),os.environ.get('PATH','')))
    os.execv(cc, [cc] + args_for(argv[1:], cfg))


def probe(exe, config, folder):
    # Check a standalone dylib and the CPython bundle used by the ctypes API.
    env = dict(os.environ, **environment(config))
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        p = Path(tmp)
        (p/'probe.cpp').write_text('''#include <functional>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <numeric>
extern "C" int probe88() {
    std::vector<int> a{3, 7};
    std::sort(a.begin(), a.end(), std::greater<int>());
    return std::abs(a.at(0)-a.at(1));
}
''')
        checks = [
            [exe, '-std=c++17', '-fPIC', '-c', 'probe.cpp', '-o', 'probe.o'],
            [exe, '-bundle', '-undefined', 'dynamic_lookup', 'probe.o', '-o', 'ext.so'],
            [exe, '-std=c++17', '-fPIC', '-shared', 'probe.cpp', '-o', 'native.so'],
            [sys.executable, '-I', '-c',
             'import ctypes,os,sys;sys.exit(0 if all(ctypes.CDLL(os.path.abspath(n)).probe88()==4 for n in ("ext.so","native.so")) else 1)']]
        for cmd in checks:
            sp.run(cmd, cwd=tmp, env=env, capture_output=True, text=True,
                   errors='replace', timeout=75, check=True)


def failure_kind(reason):
    reason = reason.lower()
    if ('arm64e.x1' in reason or
        ('unknown architecture' in reason and ('tapi' in reason or '.tbd' in reason))):
        return 'tapi_arch'
    if 'tapi error' in reason:
        return 'tapi'
    if 'file not found' in reason:
        return 'headers'
    if 'library not found' in reason or 'library not loaded' in reason:
        return 'libraries'
    return 'compile_link_load'


def install_apple(folder, adapter, write_exe, configs=None):
    meta = folder/'apple.json'
    meta.unlink(missing_ok=True)
    attempts = []
    candidates = list(choices() if configs is None else configs)
    versions = list(dict.fromkeys(c['version'] for c in candidates))
    print('A88 R03 · SDK candidates:', ', '.join(versions) or 'none',flush=True)
    failed_links = set()
    for cfg in candidates:
        key = (cfg['compiler'], cfg.get('linker'), cfg['sdk'])
        if key in failed_links:
            continue
        print('macOS SDK', cfg['version'], '/', cfg['source'], '/', cfg['strategy'], flush=True)
        write_exe(folder, 'g++', [sys.executable, '-B', adapter, '--clang', json.dumps(cfg)])
        try:
            probe(folder/'g++', cfg, folder)
        except (OSError, sp.SubprocessError) as err:
            reason = str(getattr(err, 'stderr', '') or err)
            kind = failure_kind(reason)
            attempts.append([cfg['source'], cfg['version'], cfg['strategy'], kind])
            if kind.startswith('tapi'):
                failed_links.add(key)
                print('Skipping incompatible SDK/linker pair:', kind, flush=True)
            else:
                print('Probe failed:', reason[:750].strip(), flush=True)
            continue
        meta.write_text(json.dumps(dict(cfg, available=versions, attempts=attempts)))
        print('A88 R03: C++17 / functional / bundle / dynamic library PASS')
        return
    (folder/'g++').unlink(missing_ok=True)
    meta.write_text(json.dumps(dict(failed=attempts, available=versions)))
    raise SystemExit('A88: no working local SDK/compiler pair. See the review ZIP for versions and failure classes.')
