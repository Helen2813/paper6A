import pandas as pd,numpy as np,hashlib,re
from pathlib import Path
keys='thca blca lihc hnsc stad ucec lgg sarc cesc'.split()
X=[];seen=set()
for k in keys:
 f=Path(k+'.tsv')
 ids=f.open().readline().strip().split('\t')[2:]
 assert len(ids)==len(set(ids))
 cols=sorted(i for i in ids if re.fullmatch('TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01',i))
 a=set(i[:12] for i in cols)
 assert not seen&a and len(cols)==len(a)
 seen|=a
 d=pd.read_csv(f,sep='\t',usecols=['Entrez_Gene_Id']+cols,index_col=0)
 d=d.loc[(~d.index.duplicated(False))&d.index.notna()&(d.index>0),cols]
 d.index=d.index.astype(int)
 assert d.index.is_unique
 print(k,len(ids),len(cols),len(d),d.isna().sum().sum(),flush=True)
 X.append(d.T)
v=pd.concat(X,join='inner').sort_index(axis=1).dropna(axis=1)
x=np.log2(v.to_numpy()+1)
print(x.shape,np.isnan(x).sum(),flush=True)
assert np.isfinite(x).all()
assert len(set(map(bytes,x)))==len(x)
y=np.repeat(keys,[len(a) for a in X])
for k in keys:
 z=x[y==k];r=np.corrcoef(z-np.median(z,0));np.fill_diagonal(r,-1)
 print(k,r.max(),(r>.85).sum()//2,flush=True)
np.savez('raw.npz',x=x,y=y,genes=v.columns.to_numpy(dtype=int))
