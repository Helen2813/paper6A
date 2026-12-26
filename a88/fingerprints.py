"""Supplementary Linux/Mac consistency checks only. Never promote diagnostic work to RC3 PASS."""
from pathlib import Path
import hashlib, csv, json, sys
import numpy as np

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def matrix(folder):
    # This is separate from RC3's exact digest. Same cell count, genes and cohorts,
    # identical bins at 1e-5 precision for all log-transformed expression values.
    with np.load(Path(folder)/'matrix.npz', allow_pickle=False) as d:
        x=d['x']; y=d['y']; genes=d['genes']
    if x.shape!=(3767,16302) or not np.isfinite(x).all(): raise ValueError('array QC')
    h=hashlib.sha256()
    d=hashlib.sha256()
    for chunk in np.array_split(x,60):
        h.update(chunk.tobytes());d.update(np.rint(chunk*100000).astype('<i8').tobytes())
    for chunk in (y,):
        h.update(chunk.tobytes()); d.update(chunk.tobytes())
    d.update(genes.tobytes())
    return h.hexdigest(),d.hexdigest()

def ranks(data):
    h=hashlib.sha256()
    q=hashlib.sha256()
    for label,arr in data:
        x=np.asarray(arr)
        if x.ndim!=1 or not np.isfinite(x).all(): raise ValueError("score QC")
        for a in (h,q):a.update((label+'|'+str(len(x))+'|').encode('ascii'))
        q.update(np.rint(x*10000).astype('<i8').tobytes())
        v=x[:,None]-x
        for y in (v>1e-8,v>0):
            h.update(np.packbits(y).tobytes())
    return {'pair_order_and_ties':h.hexdigest(),'rounded_scores':q.hexdigest()}

def rot(file):
    with np.load(file,allow_pickle=False) as d:
        x=d['S']
        if x.shape!=(3,723):raise ValueError('size')
        return hashlib.sha256(x.tobytes()).hexdigest(),ranks(zip('DPR',x))

def tcga(folder,predictions):
    def items():
        for k,v in csv.reader(Path(predictions).read_text().strip().splitlines()[1:]):
            if k not in 'blca cesc hnsc lgg lihc sarc stad thca ucec'.split():raise ValueError('panel')
            f=Path(folder)/(k+'_sealed.npz')
            if digest(f)!=v:raise ValueError('A71 output integrity')
            with np.load(f,allow_pickle=False) as d:
                for m in ('dem','clin','rna','joint','mix','perm','jitter'):
                    yield k+'_'+m,d[m]
    return ranks(items())

if __name__=='__main__':
    top=Path(sys.argv[1]);frozen=Path(sys.argv[2]); pred=top/'src/a71/outputs/predictions.sha.csv'
    if digest(pred)!=digest(frozen/'a71/outputs/predictions.sha.csv'):raise ValueError('A71')
    exact,m=matrix(top/'inputs')
    if exact!=(frozen/'a71/locked/matrix.sha').read_text().strip():raise ValueError('expression')
    exact,r=rot(top/'work/scores81.npz')
    if exact!=(frozen/'a79/a81/scores.sha').read_text().split()[0]:raise ValueError('Rotterdam')
    print(json.dumps(dict(matrix=m,rot=r,tcga=tcga(top/'held',pred)),indent=2))
