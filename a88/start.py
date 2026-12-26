"""Run the A88 replay from a normal full Git clone. Never writes to the checkout."""
from pathlib import Path
import os,sys,subprocess,io,zipfile,tempfile,fcntl,hashlib
base=Path(__file__).resolve().parents[1]
rc='afd31e69d43cf79adbc7ce79a420493e3a29cf69'
def git(*args):
 return subprocess.check_output(['git','-C',str(base),*args])
def main():
 if not __debug__ or sys.version_info<(3,9):raise SystemExit('Use ordinary Python 3.9+')
 os.umask(0o077)
 h=Path.home()/'.jointc84'/'a88-r01'
 if h.resolve().is_relative_to(base):raise SystemExit('Use a checkout outside ~/.jointc84')
 h.mkdir(exist_ok=True,parents=True)
 f=(h/'lock').open('a')
 if sys.argv[1:]!=['--status']:
  try:fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
  except BlockingIOError:raise SystemExit('Already running')
  if git('rev-parse','v0.1.0rc3^{}').decode().strip()!=rc:raise SystemExit('Fetch the original RC3 tag in a full clone')
  if not (h/'frozen').exists():
   with tempfile.TemporaryDirectory(dir=h) as d:
    stage=Path(d)/'src'
    with zipfile.ZipFile(io.BytesIO(git('archive','--format=zip',rc))) as z:z.extractall(stage)
    stage.rename(h/'frozen')
  for root,commit in [(base,'HEAD'),(h/'frozen',rc)]:
   if root.is_symlink() or (root/'SHA256SUMS').read_bytes()!=git('show',commit+':SHA256SUMS'):raise SystemExit('Manifest changed')
 os.environ.update(A88_PRIVATE=str(h),A88_RELEASE=git('rev-parse','HEAD').decode().strip(),PYTHONDONTWRITEBYTECODE='1')
 os.set_inheritable(f.fileno(),True)
 os.execv(sys.executable,[sys.executable,'-u','-B',str(base/'a88/runner.py'),*sys.argv[1:]])
if __name__=='__main__':main()
