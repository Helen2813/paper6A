"""Discover a usable macOS toolchain locally and test the two RC3 loading paths."""
import json
import os
from pathlib import Path
import subprocess as sp
import sys
import tempfile

# The discovered compiler name must remain clang++ even when the file is a symlink.
def choices():
    seen = set()
    for label, developer in (
        ('active', None),
        ('CLT', '/Library/Developer/CommandLineTools'),
        ('Xcode', '/Applications/Xcode.app/Contents/Developer')):
        if developer and not Path(developer).is_dir():
            continue
        env = dict(os.environ)
        env.pop('SDKROOT', None)
        if developer:
            env['DEVELOPER_DIR'] = developer

        def query(*args):
            return sp.check_output(['/usr/bin/xcrun', '--sdk', 'macosx', *args],
                                   text=True, stderr=sp.PIPE, env=env, timeout=20).strip()
        try:
            cc = Path(query('--find', 'clang++'))
            sdk = Path(query('--show-sdk-path'))
            version = query('--show-sdk-version')
        except (sp.SubprocessError, OSError) as exc:
            print('xcrun:', label, str(getattr(exc, 'stderr', '') or exc).strip()[:500])
            continue
        if not (cc.is_absolute() and cc.is_file() and os.access(cc, os.X_OK)
                and sdk.is_absolute() and sdk.is_dir()):
            continue
        key = (str(cc), str(sdk.resolve()))
        if key in seen:
            continue
        seen.add(key)
        base = dict(compiler=str(cc), sdk=str(sdk), developer=env.get('DEVELOPER_DIR', ''),
                    version=version, source=label)
        yield dict(base, headers='', strategy='sdk')
        for k, h in [('sdk-libcxx', sdk/'usr/include/c++/v1'),
                     ('toolchain-libcxx', cc.parent.parent/'include/c++/v1')]:
            if (h/'functional').is_file() and (h/'vector').is_file():
                yield dict(base, headers=str(h), strategy=k)


def args_for(flags, cfg):
    # Older CPython builds can have an obsolete SDK hard-coded in flags.
    args = []
    it = iter(flags)
    for a in it:
        if a in ('-isysroot', '--sysroot'):
            next(it, None)
        elif a == '-march=native' or a.startswith(('-isysroot', '--sysroot=', '-stdlib=')):
            continue
        else:
            args.append('-dynamiclib' if a == '-shared' else a)
    if any(a.endswith(('.cc', '.cpp', '.cxx')) for a in args):
        if cfg['headers']:
            args += ['-nostdinc++', '-isystem', cfg['headers']]
        args += ['-include', 'functional', '-include', 'cstdlib', '-include', 'utility']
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


def install_apple(folder, adapter, write_exe, configs=None):
    meta = folder/'apple.json'
    meta.unlink(missing_ok=True)
    attempts = []
    candidates = choices() if configs is None else configs
    for cfg in candidates:
        print('macOS SDK', cfg['version'], '/', cfg['source'], '/', cfg['strategy'], flush=True)
        write_exe(folder, 'g++', [sys.executable, '-B', adapter, '--clang', json.dumps(cfg)])
        try:
            probe(folder/'g++', cfg, folder)
        except (OSError, sp.SubprocessError) as err:
            reason = str(getattr(err, 'stderr', '') or err)
            kind = 'headers' if 'file not found' in reason else 'compile_link_load'
            attempts.append([cfg['source'], cfg['strategy'], kind])
            print('Probe failed:', reason[:750].strip(), flush=True)
            continue
        meta.write_text(json.dumps(cfg))
        print('A88 R02: C++17 / functional / bundle / dynamic library PASS')
        return
    (folder/'g++').unlink(missing_ok=True)
    meta.write_text(json.dumps(dict(failed=attempts)))
    raise SystemExit('A88: no working Apple SDK/compiler pair. Check the local log for the probe error.')
