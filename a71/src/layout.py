"""A52 primary tumour expression QC, globally organization-blocked split. No outcomes used."""
from pathlib import Path
import numpy as np,hashlib,re,csv,os
P=Path(__file__).resolve().parents[1]
L=P/'locked'
D=Path(os.getenv('A71_IN',P.parent/'old')).resolve()
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def seed(*parts):return int(hashlib.sha256(('|'.join(map(str,('P6_A71_R01',*parts)))).encode()).hexdigest(),16)
def split():
 for s in (L/'inputs.sha256').read_text().splitlines():
  h,v=s.split();assert digest(D/v)==h
 a=np.load(D/'matrix.npz');x=a['x'];y=a['y'];genes=a['genes']
 assert hashlib.sha256(x.tobytes()+y.tobytes()).hexdigest()==(L/'matrix.sha').read_text().strip()
 assert x.shape==(3767,16302) and len(np.unique(genes))==len(genes)
 a0=np.load(D/'raw.npz');xx=a0['x'];yy=a0['y']
 assert np.all(a0['genes']==genes) and len(xx)==3785
 lookup={hashlib.sha256(v.tobytes()).digest():i for i,v in enumerate(xx)}
 ix=np.array([lookup[hashlib.sha256(v.tobytes()).digest()] for v in x])
 assert np.array_equal(y,yy[ix]) and len(lookup)==len(xx) and len(np.unique(ix))==len(x)
 ids=[]
 for k in dict.fromkeys(yy):
  with open(D/(k+'.tsv')) as f: h=f.readline().strip().split('\t')[2:]
  v=sorted(i[:12] for i in h if re.fullmatch('TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01',i))
  assert len(v)==sum(yy==k)
  ids.extend(v)
 assert len(set(ids))==len(ids)
 ids=np.array(ids)[ix];labels={r['code']:int(r['org']) for r in csv.DictReader(open(L/'org.csv'))}
 org=np.array([labels[i[5:7]] for i in ids])
 assert len(np.unique(org))==119 and len(labels)==264
 names=np.unique(y)
 counts=np.array([np.bincount(org[y==k],minlength=1+org.max()) for k in names])
 options=np.random.default_rng(seed('global_split')).integers(0,2,(30000,counts.shape[1]),dtype=np.int8)
 fractions=options@counts.T/counts.sum(axis=1)
 loss=np.max(np.abs(fractions-.5),axis=1)+np.mean((fractions-.5)**2,axis=1)
 pick=options[np.argmin(loss)]
 test=pick[org].astype(bool)
 assert not set(org[test]).intersection(org[~test])
 return x,y,genes,ids,org,test
def roster(data):
 x,y,genes,ids,org,test=data
 rows=[]
 for k in np.unique(y):
  i=(y==k)
  rows.append([k,int(i.sum()),sum(i&~test),sum(i&test),len(set(org[i&~test])),len(set(org[i&test]))])
 return rows
if __name__=='__main__':
 data=split();rows=roster(data)
 for r in rows:print(*r)
 with open(L/'roster.csv','w') as f:
  w=csv.writer(f);w.writerow('type all train test train_groups test_groups'.split());w.writerows(rows)
 with open(L/'split.sha','w') as f:
  x,y,g,ids,org,test=data
  f.write(hashlib.sha256(ids.tobytes()+test.tobytes()+g.tobytes()).hexdigest()+'\n')
 with open(L/'seeds.csv','w') as f:
  w=csv.writer(f);w.writerow(['type','stream','seed_hex']);w.writerow(['ALL','global_split',hex(seed('global_split'))])
  for k in sorted(set(data[1])):
   for st in ['boot','permute','noise','groupboot','mutate']:w.writerow([k,st,hex(seed(k,st))])
