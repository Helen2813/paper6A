"""Secondary, post-R03 accounting. No impact on strict verification or release."""
import csv
import decimal

HASHES={'a72/out/actg_split.csv','a79/a81/scores.sha','a71/outputs/predictions.sha.csv'}
TRAIN='a79/a81/results/train.csv'
KEYS={
    'a71/outputs/comparisons.csv':(
        'type pair day clock control','n raw_pairs support_ipcw nominal_dir group_dir cert cert_dir A70_dir A69_dir separate_fast_dir intersect_dir achieved_dir exact_dir'),
    'a79/a81/results/pairs.csv':(
        'cohort q clock contrast','n events m supported both K0_lo K0_hi K1_lo K1_hi K2_lo K2_hi'),
    'a82/results/all.csv':(
        'panel cohort pair day clock focus task margin','n m kind K at10')
}

def decisions(a,e,rel):
    # Match the original order and complete key tuple. No floating-point tolerance.
    if rel not in KEYS:return None
    keys,values=(k.split() for k in KEYS[rel])
    def rows(p):
        with p.open(newline='',encoding='utf-8') as f:
            r=csv.DictReader(f)
            if not set(keys+values)<=set(r.fieldnames or ()):raise ValueError('schema')
            return list(r)
    left,right=rows(a),rows(e)
    if len(left)!=len(right) or not left:return {'aligned':False}
    def direction(z):
        lo,hi=map(decimal.Decimal,z)
        if not lo.is_finite() or not hi.is_finite() or lo>hi:raise ValueError('endpoints')
        return int(lo>0)-int(hi<0)
    changes=0
    groups={}
    for x,y in zip(left,right):
        if any(x[k]!=y[k] for k in keys):return {'aligned':False}
        changed=any(x[k]!=y[k] for k in values)
        if rel.endswith('/pairs.csv'):
            for a,b in [('sep_lo','sep_hi'),('joint_lo','joint_hi'),('lo','hi')]:
                changed |= direction((x[a],x[b]))!=direction((y[a],y[b]))
        changes+=int(changed)
        if rel=='a71/outputs/comparisons.csv':
            g='study' if y['control']=='0' else 'control_'+y['pair']
            part=groups.setdefault(g,dict(rows=0,changed_rows=0,certificate_changes=0,nominal_changes=0,other_fields_changed_rows=0))
            part['rows']+=1
            part['changed_rows']+=int(changed)
            part['certificate_changes']+=int(any(x[k]!=y[k] for k in ('cert','cert_dir')))
            part['nominal_changes']+=int(x['nominal_dir']!=y['nominal_dir'])
            part['other_fields_changed_rows']+=int(any(x[k]!=y[k] for k in y if k not in keys+values))
    out={'aligned':True,'rows':len(left),'changed_rows':changes}
    if groups:out['by_role']=groups
    return out

def accounting(state):
    phases=state['phases']
    checks=[r for v in phases.values() for r in v.get('checks',())]
    others=[r for r in checks if r['reference'] not in HASHES|{TRAIN}]
    full=(len(phases)==14 and len(checks)==52 and len({r['reference'] for r in checks})==52
          and len(others)==48 and state['api']=='PASS' and len(state['input_sha256'])==12
          and all(v.get('status') in ('PASS','DIAGNOSTIC') for v in phases.values()))
    def known(r):
        if r['equal']:return True
        if r['reference'] in HASHES:return r.get('status')=='hash_only'
        return (r['reference']==TRAIN and r.get('status')=='numeric_only'
                and r.get('max_abs_diff',1)<=1.e-10 and r.get('n_sign_changes',1)==0
                and set(r.get('changed_columns',()))<={'D','P','R'})
    vectors=[phases.get(p,{}).get('fingerprints',{}).get('verification',{}) for p in ('rot_fit','tcga_fit')]
    vectors.append(phases.get('actg',{}).get('vector_checks',{}))
    a=phases.get('tcga_eval',{}).get('median_check',{})
    complete=full and [v.get('vectors') for v in vectors]==[3,63,60] and a.get('panels')==36
    return dict(complete=complete,other_exact=sum(r['equal'] for r in others),other_checked=len(others),
                only_expected_difference_types=all(known(r) for r in checks) if full else None,
                vectors_checked=sum(v.get('vectors',0) for v in vectors),
                score_order_ids_and_bounds=all(v[k] for v in vectors for k in ('match_ids','match_order','all_bounded')) if complete else None,
                signed_gap_orders=all(v['match_gaps'] for v in vectors) if complete else None,
                median_splits=a.get('matched'),
                decisions={r['reference']:r['decisions'] for r in checks if 'decisions' in r})
