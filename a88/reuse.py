"""Read-only migration from the sealed R03 workspace. Copy only verified products.

R04 uses its own job directory. No old model forecasts are taken from a failed stage.
ACTG and TCGA fitting are always replayed when migrating to R04.
"""
from pathlib import Path
import json
import os
import shutil
import tempfile

R03 = '8cc7495ce36d8548beb7a6eb48e74dbbb9b3857f20b4fcee755e1e9691f121d0'
R04 = '2f6224b2adc9297a135478506c73a8d7a01bd34bf1cea7ecbfcf68c584138c09'
REUSE = ('build','offline','rot_fit','rot','tcga_data')

def import_stage(ph, env, identity, root, key, objects, calc, digest, stamps):
    if ph not in REUSE:
        return False
    old=root.parent/('job-'+identity[:14])
    if not old.is_dir() or old.is_symlink() or old==root:
        return False
    stamp=old/'stamps'/(ph+'.json')
    if not stamp.is_file() or stamp.is_symlink():
        return False
    try:
        data=json.loads(stamp.read_text())
        if data.get('key')!=key or data.get('status') not in ('PASS','DIAGNOSTIC'):
            return False
        use=env.copy()
        for name in ['ROOT','WORK','A82_PRIVATE','A71_PRIVATE','A71_IN']:
            use[name]=str(old/Path(use[name]).relative_to(root))
        artifacts=objects(ph,use)
        if not artifacts or any(not p.is_file() or p.is_symlink() or p.resolve()!=p for p in artifacts):
            return False
        ref={str(p.relative_to(old)):digest(p) for p in artifacts}
        if data.get('artifacts')!=ref:
            return False
        # Only restore into a fresh target. Never overwrite user files.
        if any((root/name).exists() or (root/name).is_symlink() for name in ref):
            return False
        for name,h in ref.items():
            dest=root/name
            dest.parent.mkdir(exist_ok=True,parents=True)
            if dest.parent.resolve()!=dest.parent:
                return False
            with tempfile.NamedTemporaryFile(dir=dest.parent,delete=False) as tmp:
                scratch=Path(tmp.name)
            try:
                shutil.copy2(old/name,scratch)
                if digest(scratch)!=h:
                    return False
                os.replace(scratch,dest)
            finally:
                scratch.unlink(missing_ok=True)
        calc(stamps/(ph+'.json'),data)
        return True
    except (OSError,TypeError,KeyError,ValueError):
        return False

def allowed(mode,v):
    """Eligibility for an isolated downstream diagnostic ONLY."""
    if mode=='matrix':
        return bool(v['binned'])
    u=v.get('verification',{})
    return bool(mode in ('tcga','rot') and v.get('rank_and_tie_agreement')
                and u.get('match_ids') and u.get('match_order') and u.get('all_bounded'))


def forensic(mode,v):
    """Separate post-R04 downstream path. Never an acceptance test."""
    if mode!='tcga' or v['exact'] or not v.get('training_exact'):return False
    u=v['verification']
    if not (v['rank_and_tie_agreement'] and u['match_ids'] and u['match_order']
            and u['vectors']==63 and len(u['panels'])==9 and u['upper'] is not None):
        return False
    return all(p['index_order'] and p['vectors']==7 and not p['order_miss']
               and set(p['gap_order_miss'])<={'clin-perm','jitter-clin','clin-clin'}
               for p in u['panels'].values())
