"""Post-R04 localisation. No scores, IDs or group membership are exported."""
from pathlib import Path
import hashlib, json
import numpy as np
import vectors
HERE=Path(__file__).resolve().parent
REF=HERE/'thca05.json'
P=range(20,9,-1)

def parts(job,reference=False):
    f=job/'work/tcga71/outputs/predictions.sha.csv'
    if reference and f.read_bytes()!=(HERE.parent/'a71/outputs/predictions.sha.csv').read_bytes():
        raise ValueError('Need exact replay')
    p=job/'held/thca_sealed.npz'
    if 'thca,'+vectors.fp.digest(p) not in f.read_text().splitlines():
        raise ValueError('Invalid THCA seal')
    with np.load(p,allow_pickle=False) as z:
        x=vectors.vector(z['rna'])
    if len(x)!=203:raise ValueError('THCA size')
    # Fixed consecutive blocks, each at least 25 entries. 64 shifted grids.
    out=[]
    for i,a in enumerate(np.array_split(x,8)):
        grids={}
        for b in P:
            u=np.ldexp(a,b+6)
            if not np.max(np.abs(u))<2**61:raise ValueError('scale')
            u=np.floor(u).astype('<i8')
            grids[str(b)]=[hashlib.sha256(bytes([i,b,j])+((u+j)//64).astype('<i8').tobytes()).hexdigest() for j in range(64)]
        out.append(grids)
    return out

def audit(job):
    ref=json.loads(REF.read_text())
    bounds=[]
    for left,right in zip(parts(job),ref,strict=True):
        hit=next((b for b in P if any(i==j for i,j in zip(left[str(b)],right[str(b)],strict=True))),None)
        bounds.append(None if hit is None else 2.**(-hit))
    return dict(blocks=len(bounds),per_block_upper=None if None in bounds else max(bounds),
                all_blocks_within_original_limit=all(b is not None and b<=2.**(-vectors.LIMIT) for b in bounds))

if __name__=='__main__':
    import sys
    print(json.dumps(parts(Path(sys.argv[1]),True),separators=(',',':')))
