"""A88. Frozen RC3 replay contract. All paths are local, never publish raw generated outputs."""
from pathlib import Path

PHASES=('build','offline','actg','rot_fit','rot','tcga_data','tcga_fit','tcga_eval','mask','multi','study','refine','last','audit')
TUMOURS=('blca','cesc','hnsc','lgg','lihc','sarc','stad','thca','ucec')

def paths(env):
    return tuple(Path(env[n]) for n in ('ROOT','WORK','A82_PRIVATE','A71_PRIVATE','A71_IN'))

def pairs(phase,env):
    """(actual, expected) paths in comparison order. All generated files are outside the reference tree."""
    r,w,b,p,t=paths(env)
    if phase not in PHASES: raise ValueError(phase)
    def at(dst,src,files):
        return [(dst/f,src/f) for f in files.split()]
    if phase=='offline':
        return [(w/'solver_qc.json',r/'a75/results/solver_qc.json'),(w/'control.json',r/'a79/a80/weighted/control.json'),
                *at(w,r/'a83','check.json small.json stress.json'),(w/'three.json',r/'a82/three/technical.json'),
                (w/'test_last.json',r/'a82/results/test_last.json')]
    if phase=='actg':
        return at(w/'actg72/out',r/'a72/out','actg_split.csv actg_scores.csv actg_pairs.csv actg_regret.csv')
    if phase=='rot_fit':
        return [(w/'p81/scores.sha',r/'a79/a81/scores.sha'),(w/'p81/train.csv',r/'a79/a81/results/train.csv')]
    if phase=='rot':
        return [*at(w/'p81',r/'a79/a81/results','extra.csv models.csv oracle.json pairs.csv panels.csv'),
                (w/'separate.json',r/'a82/separate/summary.json'),(w/'rot.json',r/'a83/rot.json'),(w/'km.csv',r/'km84.csv')]
    if phase=='tcga_fit':
        return at(w/'tcga71/outputs',r/'a71/outputs','predictions.sha.csv training.csv')
    if phase=='tcga_eval':
        return at(w/'tcga71/outputs',r/'a71/outputs','by_day.csv by_pair.csv by_tumour.csv cohorts.csv comparisons.csv nominal.csv sensitivity7.csv')
    if phase=='mask':
        return at(w/'public',r/'a79/results','by_truth.csv leave_one_out.csv panels.csv per_comparison.csv per_model.csv per_tumour.csv summary.csv totals.csv')
    if phase=='multi':
        return [*at(w/'p80',r/'a79/a80/results','models.csv pairs.csv panels.csv ucec.csv'),(w/'example12.json',r/'a79/a80/example12.json'),
                (w/'table.csv',r/'a82/three/table.csv')]
    if phase=='study': return at(b,r/'a82/results','detail.csv')
    if phase=='refine': return at(b,r/'a82/results','refined.csv')
    if phase=='last': return at(b,r/'a82/results','last.json all.csv counts.csv ten.csv')
    if phase=='audit': return at(w,r/'a83','real.json reverse.json')
    return []

def artifacts(phase,env):
    """All required inputs for resuming downstream stages, in addition to paired outputs. Never export this list blindly."""
    r,w,b,p,t=paths(env)
    current=[a for a,ref in pairs(phase,env)]
    if phase=='build':
        current.extend([r/x for x in ('a72/common/core.so','a72/common/candidate.so','a72/budget/local.so','a72/budget/path.so','a73/extra/libledger.so')])
        current.extend([w/'disabled',w/'prefix75.so',w/'weighted/libmix80.so'])
        current.extend(b/x for x in ('direct.so','tight.so','last.so','sweep.so'))
        current.extend(f for d in (r,w/'weighted') for f in sorted(d.rglob('*')) if f.is_file() and '__pycache__' not in f.parts)
    elif phase=="actg":
        current.extend([w/"speff2trial_1.0.5.tar.gz"])
        current.extend(f for f in sorted((w/"actg72").rglob("*")) if f.is_file() and "__pycache__" not in f.parts)
    elif phase=='rot_fit': current.extend([w/'rotterdam.csv',w/'scores81.npz'])
    elif phase=='tcga_data': current.extend([p/'blinded.xlsx',t/'raw.npz',t/'matrix.npz',*(t/(k+'.tsv') for k in TUMOURS)])
    elif phase=='tcga_fit':
        current.extend(p/(k+'_sealed.npz') for k in TUMOURS)
        current.extend([w/'tcga71/src/core.so',w/'tcga71/src/candidate.so'])
        current.extend(f for f in sorted((w/'tcga71').rglob('*')) if f.is_file() and 'outputs' not in f.parts and '__pycache__' not in f.parts)
    return list(dict.fromkeys(current))
