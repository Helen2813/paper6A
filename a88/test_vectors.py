"""Post-R03 regression checks use synthetic fixtures. No data download."""
from pathlib import Path
import tempfile
import unittest
import numpy as np
from vectors import mark, compare_mark, panel, compare_panel
from reuse import allowed, forensic
from summary04 import decisions, accounting

class Tests(unittest.TestCase):
    def diff(self,x,y):
        return compare_mark(mark('s',np.array(x,float)),mark('s',np.array(y,float)))

    def test_boundary(self):
        x=np.array([-1.,np.nextafter(.00005,-np.inf),1.])
        y=x.copy()
        y[1]=np.nextafter(.00005,np.inf)
        for sign in (1,-1):
            a=self.diff(sign*x,sign*y)
            self.assertTrue(a['within'] and a['order'])
            self.assertFalse(a['exact'] or a['legacy'])
            self.assertLess(max(abs(x-y)),a['bound'])
        self.assertEqual(self.diff(x,x)['bound'],0)

    def test_large_shift_and_ties(self):
        a=self.diff([1,2,3],[1.01,2.01,3.01])
        self.assertTrue(a['order'])
        self.assertFalse(a['within'])
        for x,y in [([0,1.1e-8],[0,.9e-8]),([0,0],[0,1e-12]),([0,1],[1,0])]:
            self.assertFalse(self.diff(x,y)['order'])
        with self.assertRaises(ValueError):self.diff([1,2],[1,np.nan])

    def test_gaps_and_indices(self):
        def get(x,ids):
            return panel('fake',dict(X=np.array(x),Y=np.array([0.,1.,2.])),
                         [np.array(ids)],[('X','Y')])
        ref=get([1.,2.,4.],[1,2,3])
        z=compare_panel(get([1.,2.-1e-10,4.],[1,2,3]),ref)
        self.assertEqual(z['gap_order_miss'],['X-Y'])
        self.assertFalse(z['order_miss'])
        self.assertFalse(compare_panel(get([1.,2.,4.],[2,1,3]),ref)['index_order'])

    def test_gate(self):
        q=dict(match_ids=True,match_order=True,all_bounded=True)
        d=dict(verification=q,binned=False,rank_and_tie_agreement=True)
        self.assertTrue(allowed('tcga',d))
        self.assertFalse(allowed('matrix',d))
        self.assertFalse(allowed('tcga',dict(d,rank_and_tie_agreement=False)))
        for k in q:
            self.assertFalse(allowed('rot',dict(d,verification={**q,k:False})))

    def test_downstream_is_not_acceptance(self):
        panels={i:dict(index_order=True,vectors=7,order_miss=[],gap_order_miss=['clin-perm']) for i in range(9)}
        u=dict(match_ids=True,match_order=True,all_bounded=False,vectors=63,panels=panels,upper=2.**-10)
        d=dict(verification=u,rank_and_tie_agreement=True,training_exact=True,exact=False)
        self.assertFalse(allowed('tcga',d))
        self.assertTrue(forensic('tcga',d))
        self.assertFalse(forensic('rot',d))
        for k in ('training_exact','rank_and_tie_agreement'):
            self.assertFalse(forensic('tcga',dict(d,**{k:False})))
        for k in ('match_ids','match_order','upper'):
            self.assertFalse(forensic('tcga',dict(d,verification={**u,k:None})))
        panels[0]['gap_order_miss'].append('clin-rna')
        self.assertFalse(forensic('tcga',d))

    def test_accounting(self):
        s=dict(phases={},api='NOT_RUN')
        self.assertFalse(accounting(s)['complete'])
        with tempfile.TemporaryDirectory() as tmp:
            a=Path(tmp)/'a';b=Path(tmp)/'b'
            row='panel,cohort,pair,day,clock,focus,task,margin,n,m,kind,K,at10\nA,B,X,365,C,0,Y,0,12,3,Z,1,no\n'
            a.write_text(row)
            for old,new,expect in [('1,no','1,no',0),('1,no','2,no',1),('1,no','1,yes',1)]:
                b.write_text(row.replace(old,new))
                self.assertEqual(decisions(a,b,'a82/results/all.csv')['changed_rows'],expect)
            b.write_text(row.replace('365','730'))
            self.assertFalse(decisions(a,b,'a82/results/all.csv')['aligned'])

if __name__=='__main__':unittest.main()
