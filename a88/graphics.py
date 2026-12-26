"""Rebuild aggregate figures/tables outside Git. Optional original post hoc CI replay."""
import sys,os,hashlib,subprocess,tempfile,shutil,csv,argparse
from pathlib import Path
if not __debug__:raise ValueError("Use unoptimized Python")
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def cp(a,b):b.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(a,b)
def run(p,*args):subprocess.run([sys.executable,'-B',p,*args],check=True)
def main():
 a=argparse.ArgumentParser(description=__doc__)
 a.add_argument('out',type=Path)
 a.add_argument('--rotterdam',type=Path,help='Optional local verified input CSV for exact IPCW replay')
 a.add_argument('--sealed',type=Path,help='Trusted local scores81.npz, otherwise reconstruct from training records')
 opt=a.parse_args();P=Path(__file__).resolve().parent;src=P.parent;extras=P/'extras'
 out=opt.out.resolve()
 if out==src or src in out.parents or out.exists():raise ValueError('Use a new output directory outside the repository')
 out.mkdir(parents=True,mode=0o700)
 with tempfile.TemporaryDirectory() as t:
  w=Path(t)
  for r in csv.DictReader((extras/'figure_inputs.tsv').open(),delimiter='\t'):
   f=src/r['A84C_path']
   if sha(f)!=r['SHA256']:raise RuntimeError('Source mismatch: '+str(f))
   cp(f,w/'rebuild/data'/r['input'])
  for d in ['tables','results','figures']:(w/d).mkdir()
  cp(extras/'build86.py',w/'rebuild/build.py')
  run(w/'rebuild/build.py')
  for name in ['a82/results/all.csv','a71/src/models.py','a79/src/fit81.py','a79/a81/results/pairs.csv','a79/a81/scores.sha']:
   cp(src/name,w/'source'/name)
  for f in ['intervals.py','fig87.py','replicate87.py']:cp(extras/f,w/'tools'/f)
  cp(extras/'Rotterdam_IPCW95_posthoc.csv',w/'results/Rotterdam_IPCW95_posthoc.csv')
  if opt.sealed and not opt.rotterdam:raise ValueError('Also supply --rotterdam')
  if opt.rotterdam:
   run(w/'tools/replicate87.py','--code',src,'--rotterdam',opt.rotterdam,*(['--sealed',opt.sealed] if opt.sealed else []))
  run(w/'tools/fig87.py')
  if sha(extras/'Rotterdam_margins.csv')!=sha(w/'results/Rotterdam_margins.csv'):raise ValueError('Margin table mismatch')
  for d in ['figures','tables','results']:shutil.copytree(w/d,out/d)
 print('Rebuilt figures and tables:',out)
if __name__=='__main__':main()
