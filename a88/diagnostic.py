"""Isolated cross-platform diagnostics. Not part of strict RC3. Never touches the reference tree.
The caller permanently marks the affected run HOLD. Only the private derived-input bindings
are made local to let later checks explain the discrepancy. No patient-level reference data."""
from pathlib import Path
import os,json,sys,hashlib,shutil
import fingerprints as fp
def require(v):
 if not v:raise ValueError('A88 diagnostic integrity check')
def bind(root, name, member):
 p=root/name
 lines=p.read_bytes().splitlines(True)
 n=0
 for i,ln in enumerate(lines):
  if ln[66:].strip().decode()==member:
   n+=1;lines[i]=fp.digest(root/member).encode()+ln[64:]
 require(n==1);p.write_bytes(b''.join(lines))
def check(mode):
 r,w,t,p=[Path(os.environ[k]) for k in ('ROOT','WORK','A71_IN','A71_PRIVATE')]
 ref=json.loads(Path(__file__).with_name('linux_fingerprints.json').read_text())
 if mode=='matrix':
  raw,q=fp.matrix(t)
  same=(raw==(r/'a71/locked/matrix.sha').read_text().strip())
  return raw,dict(exact=same,binned=(q==ref['matrix']))
 if mode=='rot':
  raw,rr=fp.rot(w/'scores81.npz')
  require(raw==(w/'p81/scores.sha').read_text().split()[0])
  same=raw==(r/'a79/a81/scores.sha').read_text().split()[0]
 elif mode=='tcga':
  f=w/'tcga71/outputs/predictions.sha.csv'
  rr=fp.tcga(p,f);raw=fp.digest(f)
  same=raw==fp.digest(r/'a71/outputs/predictions.sha.csv')
 else:raise ValueError(mode)
 return raw,dict(exact=same,rank_and_tie_agreement=rr['pair_order_and_ties']==ref[mode]['pair_order_and_ties'],binned=rr['rounded_scores']==ref[mode]['rounded_scores'])
def corroborate(mode, v):
 # Preserve R03's raw and rounded diagnostics. A new test can only
 # authorise a private continuation, never a strict result.
 if mode not in ('tcga','rot'):
  return v
 import vectors
 job=Path(os.environ['WORK']).resolve().parent
 u=vectors.summarize(mode,job)
 if mode=='tcga':
  from localize05 import audit
  t=job/'work/tcga71/outputs/training.csv'
  ref=Path(__file__).resolve().parents[1]/'a71/outputs/training.csv'
  v=dict(v,training_exact=t.read_bytes()==ref.read_bytes(),thca_rna05=audit(job))
 return dict(v,verification=u)

from reuse import allowed,forensic

def isolated(path,modes):
 r=Path(os.environ['ROOT']);w=Path(os.environ['WORK'])
 require(path.parent==r.parent and path.name.startswith('diagnosis-') and not path.exists())
 shutil.copytree(r,path)
 for mode in modes:
  raw,v=check(mode)
  v=corroborate(mode,v)
  if mode=='tcga':
   require(v['training_exact'] and raw==os.environ.get('A88_LOCAL_SEAL'))
  require(not v['exact'] and (allowed(mode,v) or forensic(mode,v)))
  if mode=='matrix':
   d=path/'a71'
   (d/'locked/matrix.sha').write_text(raw)
   bind(d,'LOCK71','locked/matrix.sha');bind(d,'FREEZE.sha','LOCK71')
   for rel in ['locked/matrix.sha','LOCK71','FREEZE.sha']:bind(d,'MANIFEST.sha256',rel)
  if mode=='rot':
   f=path/'a79/a81/scores.sha'
   orig=f.read_text().split()[0]
   f.write_text(f.read_text().replace(orig,raw));bind(path/'a79','MANIFEST.sha256','a81/scores.sha')
   # Only the separate-score check has its input digest as a literal.
   q=path/'a82/separate/separate.py';s=q.read_text()
   require(s.count(orig)==1);q.write_text(s.replace(orig,raw))
   bind(path/'a82','MANIFEST.sha256','separate/separate.py')
  if mode=='tcga':
   for d,n in [('a71','outputs/predictions.sha.csv'),('a72','audit/predictions.sha.csv')]:
    f=path/d/n
    require(fp.digest(f)==fp.digest(r/'a71/outputs/predictions.sha.csv'))
    shutil.copyfile(w/'tcga71/outputs/predictions.sha.csv',f)
    bind(path/d,'MANIFEST.sha256',n)
 (path/'NOT_RC3_PASS').write_text('DIAGNOSTIC ONLY\n'+','.join(modes))
if __name__=='__main__':
 if not __debug__:raise RuntimeError()
 if sys.argv[1]=='check':print(json.dumps(corroborate(sys.argv[2],check(sys.argv[2])[1])))
 else:isolated(Path(sys.argv[1]),sys.argv[2:])
