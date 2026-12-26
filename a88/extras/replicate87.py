"""Reproduce the twelve Rotterdam CIs in a temporary private directory. Does not download or publish data."""
import sys,os,subprocess,shutil,tempfile,hashlib,argparse
from pathlib import Path
if not __debug__:raise ValueError('Use Python without -O')
a=argparse.ArgumentParser()
a.add_argument('--code',type=Path,required=True,help='extracted source root of JointC84 RC3 or RC2')
a.add_argument('--rotterdam',type=Path,required=True,help='pinned rotterdam.csv')
a.add_argument('--sealed',type=Path,help='optional trusted local A81 scores81.npz. If absent, first reconstruct the sealed scores using the original training code.')
o=a.parse_args();code=o.code.resolve();here=Path(__file__).resolve().parent;top=here.parent
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def run(*cmd):subprocess.run([sys.executable,'-B',*cmd],env=env,check=True)
assert sha(o.rotterdam)=='62703670d3be5d49c5476fb7131b020bdca9f1c25bb4522fd6abe8f9dab61f1b'
for z in ('a71/src/models.py','a79/src/fit81.py','a79/a81/results/pairs.csv','a79/a81/scores.sha'):
 assert sha(code/z)==sha(top/'source'/z),z
with tempfile.TemporaryDirectory(prefix='replayA87_') as d:
 w=Path(d);(w/'tools').mkdir();(w/'results').mkdir()
 env=dict(os.environ,WORK=d,ROOT=str(code),OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
 shutil.copyfile(o.rotterdam,w/'rotterdam.csv')
 if o.sealed:
  shutil.copyfile(o.sealed,w/'scores81.npz')
 else:
  run(code/'a79/src/fit81.py')
  for z,t in [('scores.sha','scores.sha'),('train.csv','results/train.csv')]:
   assert sha(w/'p81'/z)==sha(code/'a79/a81'/t),z
 shutil.copyfile(here/'intervals.py',w/'tools/intervals.py')
 run(w/'tools/intervals.py')
 n='Rotterdam_IPCW95_posthoc.csv'
 assert sha(w/'results'/n)==sha(top/'results'/n),'Bootstrap output bytes differ. Inspect the Python environment and numerical backend.'
 print('A87 PASS 12/12, SHA-256',sha(w/'results'/n))
