"""A88 build adapters. Creates private launchers, never edits RC3 or system tools."""
from pathlib import Path
import os, sys, shlex, shutil, subprocess, tempfile

def write_exe(folder, name, argv):
    """Quoted command prefix, no shell interpolation of user-provided paths."""
    with tempfile.NamedTemporaryFile('w', dir=folder, delete=False) as f:
        f.write('#!/bin/sh\nexec ' + shlex.join(list(map(str, argv))) + ' "$@"\n')
    os.chmod(f.name, 0o700)
    os.replace(f.name, folder / name)

def install(folder):
    folder = Path(folder).absolute()
    folder.mkdir(mode=0o700, parents=True, exist_ok=True)
    if sys.platform == 'darwin':
        from apple import install_apple
        install_apple(folder, Path(__file__).resolve(), write_exe)
    if sys.platform == 'darwin' or not shutil.which('sha256sum'):
        # Standard macOS shasum supports the checksum format and all options
        # used by RC3. Check correct *and wrong* digests to fail closed.
        sha = '/usr/bin/shasum' if sys.platform == 'darwin' else shutil.which('shasum')
        if not sha or not os.access(sha, os.X_OK):
            raise SystemExit("shasum with SHA-256 support is required.")
        write_exe(folder, 'sha256sum', [sha, '-a', '256'])
        correct = 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855'
        with tempfile.TemporaryDirectory(dir=folder) as d:
            Path(d, 'empty file').touch()
            for h, ok in [(correct, True), ('0' * 64, False)]:
                result = subprocess.run([folder/'sha256sum', '--quiet', '-c', '-'],
                                        cwd=d, input=h + '  empty file\n',
                                        text=True, capture_output=True)
                if (result.returncode == 0) != ok:
                    raise SystemExit('SHA-256 adapter self-test failed')
        print("A88: private SHA-256 adapter verified.")

if __name__ == '__main__':
    if len(sys.argv) >= 3 and sys.argv[1] == '--clang':
        from apple import invoke
        invoke(sys.argv[2:])
    elif len(sys.argv) == 2:
        install(sys.argv[1])
    else:
        raise SystemExit('Usage: python3 configure.py PRIVATE_BIN')
