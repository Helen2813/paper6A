"""Post-R03 diagnostics for already sealed predictions. Never changes RC3 or its strict verdict.

Reference entries describe complete vectors, not individual observations.
Regenerate with: python3 a88/vectors.py reference PRIVATE_JOB > /tmp/reference.json
Only a replay with original prediction digests can generate a baseline.
"""
import csv
import hashlib
import itertools
import json
import os
from pathlib import Path
import sys
import numpy as np
import fingerprints as fp
from expected import TUMOURS

HERE = Path(__file__).resolve().parent
ORIG = HERE.parent
REF = HERE/'linux_vectors.json'
MODELS = ('dem','clin','rna','joint','mix','perm','jitter')
BITS = (40, 32, 26, 22, 20, 18, 16, 14, 10)
LIMIT = 14
SHIFTS = 16
SCHEMA = 'A88-R04-vector-v1'

def need(ok, reason):
    if not ok:
        raise ValueError(reason)

def digest(*parts):
    h = hashlib.sha256()
    for part in parts:
        h.update(len(part).to_bytes(8,'little'))
        h.update(part)
    return h.hexdigest()

def vector(x):
    y = np.asarray(x)
    need(y.dtype.kind == 'f' and y.dtype.itemsize == 8 and y.ndim == 1 and
         len(y) > 1 and np.isfinite(y).all(), 'invalid score vector')
    return np.ascontiguousarray(y,dtype='<f8')

def bins(x, bits):
    # floor((floor(x*2**(p+4))+j)/16) is exactly floor(x*2**p+j/16).
    # ldexp with a positive exponent scales the binary64 significand exactly.
    z = np.ldexp(x,bits+4)
    need(np.max(np.abs(z)) < 2**61, 'grid limit')
    u = np.floor(z).astype('<i8')
    for j in range(SHIFTS):
        yield ((u+j)//SHIFTS).astype('<i8',copy=False)

def order(x):
    d = x[:,None]-x
    return digest(np.packbits(d>0).tobytes(), np.packbits(d>1e-8).tobytes())

def mark(label, x):
    y = vector(x)
    base = (SCHEMA+'|'+label+'|'+str(len(x))+'|').encode()
    return dict(n=len(x), raw=digest(base,y.tobytes()), order=order(y),
                legacy=digest(base,np.rint(y*10000).astype('<i8').tobytes()),
                grids={str(p):[digest(base,bytes([p,j]),a.tobytes())
                               for j,a in enumerate(bins(y,p))] for p in BITS})

def compare_mark(a,b):
    need(a['n']==b['n'],'length mismatch')
    hit = next((p for p in BITS if any(x==y for x,y in
                zip(a['grids'][str(p)],b['grids'][str(p)],strict=True))),None)
    same = a['raw']==b['raw']
    return dict(order=a['order']==b['order'], legacy=a['legacy']==b['legacy'], exact=same,
                bound=0 if same else (None if hit is None else 2.**(-hit)),
                within=same or (hit is not None and hit>=LIMIT))

def panel(name, columns, ids, pairs):
    m = {lab:mark(name+'/'+lab,score) for lab,score in columns.items()}
    need(all(len(a)==len(next(iter(columns.values()))) for a in ids),'alignment')
    # Also check raw gap order used by the two signs of the witness search.
    gaps = {}
    for a,b in pairs:
        gap = vector(columns[a])-vector(columns[b])
        gaps[a+'-'+b] = digest(*(np.argsort(gap*s,kind='stable').astype('<i8').tobytes()
                                 for s in (1,-1)))
    return dict(index=digest(*(np.ascontiguousarray(x).tobytes() for x in ids)),marks=m,gaps=gaps)

def compare_panel(local, ref):
    need(local['marks'].keys()==ref['marks'].keys() and local['gaps'].keys()==ref['gaps'].keys(),
         'model mismatch')
    rows = {k:compare_mark(v,ref['marks'][k]) for k,v in local['marks'].items()}
    return dict(index_order=local['index']==ref['index'], vectors=len(rows),
                exact=sum(v['exact'] for v in rows.values()),
                grid_miss=[k for k,v in rows.items() if not v['legacy']],
                order_miss=[k for k,v in rows.items() if not v['order']],
                gap_order_miss=[k for k,v in local['gaps'].items() if ref['gaps'][k]!=v],
                unverified=[k for k,v in rows.items() if not v['within']],
                abs_upper={k:v['bound'] for k,v in rows.items()})

def tcga(job, baseline):
    f=job/'work/tcga71/outputs/predictions.sha.csv'
    if baseline:
        need(f.read_bytes()==(ORIG/'a71/outputs/predictions.sha.csv').read_bytes(),'Linux TCGA baseline')
    items=list(csv.reader(f.read_text().splitlines()))[1:]
    need([k for k,h in items]==list(TUMOURS),'cohort order')
    for k,h in items:
        p=job/'held'/(k+'_sealed.npz')
        need(fp.digest(p)==h,'local TCGA forecast digest')
        with np.load(p,allow_pickle=False) as d:
            cols={m:d[m] for m in MODELS}
            need(set(d.files)==set(MODELS)|{'ids','org'},'TCGA schema')
            yield k,panel(k,cols,[d['ids'],d['org']],
                          [('joint','clin'),('clin','dem'),('clin','rna'),('mix','joint'),
                           ('clin','perm'),('jitter','clin'),('clin','clin'),('joint','rna')])

def rot(job,baseline):
    w=job/'work'
    f=w/'p81/scores.sha'
    if baseline:
        need(f.read_bytes()==(ORIG/'a79/a81/scores.sha').read_bytes(),'Linux Rotterdam baseline')
    with np.load(w/'scores81.npz',allow_pickle=False) as d:
        need(hashlib.sha256(d['S'].tobytes()).hexdigest()==f.read_text().split()[0],'local Rotterdam forecast digest')
        need(d['S'].shape==(3,723),'Rotterdam size')
        yield 'rotterdam',panel('rotterdam',dict(zip('DPR',d['S'])),[d['ids']],itertools.combinations('DPR',2))

def actg(job,baseline):
    # The original trial saves just the joint digest. Recreate and authenticate
    # the two prediction matrices from its own train/test splits in a fresh process.
    w=job/'work'; d=w/'actg72'; f=d/'out/actg_split.csv'
    if baseline:
        need(f.read_bytes()==(ORIG/'a72/out/actg_split.csv').read_bytes(),'Linux ACTG baseline')
    for row in (ORIG/'a72/LOCK_ACTG').read_text().splitlines():
        h,n=row.split('  ',1)
        need(fp.digest(d/n)==h,'ACTG module lock')
    os.environ['ACTG_ARCHIVE']=str(w/'speff2trial_1.0.5.tar.gz')
    sys.path.insert(0,str(d/'actg'))
    import trial as tr
    need(Path(tr.__file__).resolve()==(d/'actg/trial.py').resolve(),'ACTG import')
    df=tr.read(); t=df.days.to_numpy(float);e=df.cens.to_numpy(bool)
    rows=list(csv.DictReader(f.read_text().splitlines()))
    need(len(rows)==10,'ACTG split count')
    for j,row in enumerate(rows):
        a,b=tr.samp(t,e,1068,tr.rng(j,'outer'))
        fit,_=tr.fitted(tr.features(df.iloc[a]),t[a],e[a],j)
        raw=fit(tr.features(df.iloc[b]))
        perturb=fit(tr.features(df.iloc[b],tr.rng(j,'features')))
        need(int(row['split'])==j and hashlib.sha256(np.vstack(raw+perturb).tobytes()).hexdigest()
             ==row['score_hash'],'local ACTG forecast digest')
        label='split'+str(j)
        yield label,panel(label,dict(zip(('M1','M2','M3','J1','J2','J3'),raw+perturb)),
                          [b],itertools.combinations(('M1','M2','M3'),2))

def high(job):
    # Post-evaluation A79 diagnostic, never requested at model fitting.
    import pandas as pd
    sheet=job/'held/blinded.xlsx'
    need(fp.digest(sheet)==(ORIG/'a71/locked/cdr.sha').read_text().strip(),'CDR')
    x=pd.read_excel(sheet,sheet_name='TCGA-CDR',usecols=['bcr_patient_barcode','OS','OS.time','type']).set_index('bcr_patient_barcode')
    for k in TUMOURS:
        with np.load(job/'held'/(k+'_sealed.npz'),allow_pickle=False) as d:
            r=x.loc[d['ids']]
            need(r.type.str.lower().eq(k).all(),'CDR codes')
            t=pd.to_numeric(r['OS.time'],errors='coerce').to_numpy(float)
            e=pd.to_numeric(r.OS,errors='coerce').to_numpy(float)
            ok=np.isfinite(t)&(t>=0)&(np.floor(t)==t)&np.isin(e,[0,1])
            for q in (365,730,1095,1825):
                use=ok&((t>q)|(e==1));z=d['clin'][use]
                yield k+'_'+str(q),digest(use.tobytes(),(z>np.median(z)).tobytes())

def summarize(kind,job):
    ref=json.loads(REF.read_text())
    need(ref['schema']==SCHEMA,'reference format')
    if kind=='median':
        v=dict(high(job))
        return dict(panels=len(v),matched=v==ref['median'])
    v=dict({'actg':actg,'rot':rot,'tcga':tcga}[kind](job,False))
    need(v.keys()==ref[kind].keys(),'panel list')
    rows={k:compare_panel(a,ref[kind][k]) for k,a in v.items()}
    widths=[b for a in rows.values() for b in a['abs_upper'].values()]
    return dict(vectors=len(widths),match_ids=all(a['index_order'] for a in rows.values()),
                match_order=all(not a['order_miss'] for a in rows.values()),
                match_gaps=all(not a['gap_order_miss'] for a in rows.values()),
                all_bounded=all(not a['unverified'] for a in rows.values()),
                upper=None if None in widths else max(widths),panels=rows)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Use ordinary Python')
    action=sys.argv[1];job=Path(sys.argv[2]).resolve()
    if action=='reference':
        data={k:dict(fn(job,True)) for k,fn in [('tcga',tcga),('rot',rot),('actg',actg)]}
        data.update(median=dict(high(job)),schema=SCHEMA)
    else:data=summarize(action,job)
    print(json.dumps(data,sort_keys=True,separators=(',',':'),allow_nan=False))
