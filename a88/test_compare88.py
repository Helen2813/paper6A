import tempfile
from pathlib import Path
import sys, unittest
import json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from compare88 import compare
class Compare(unittest.TestCase):
 def c(self,actual,ref,name='t.csv'):
  with tempfile.TemporaryDirectory() as tmp:
   a, e=Path(tmp)/'input', Path(tmp)/name
   a.write_text(actual);e.write_text(ref)
   x=compare(a,e);json.dumps(x,allow_nan=False)
   if actual!=ref:self.assertFalse(x['equal'])
   return x
 def test_all(self):
  from expected import pairs, PHASES
  p=Path(__file__).resolve().parent.parent
  env={key:str(p) for key in ('ROOT','WORK','A82_PRIVATE','A71_IN','A71_PRIVATE')}
  files=[f for st in PHASES for _,f in pairs(st,env)]
  self.assertEqual(len(set(files)),52)
  self.assertEqual(sum(f.suffix=='.csv' for f in files),37)
  for f in files:
   z=compare(f,f);self.assertTrue(z['equal'],f)
   s=f.read_text()
   z=self.c(s+' ' if f.suffix=='.json' else s.rstrip('\r\n')+'\r\n',s,f.name)
   self.assertEqual(z['status'],'formatting_only',f)
 def test_int(self):
  for t in ('n\n0.0\n','n\n0\n','n\n0.0\n1.0\n'):
   z=self.c(t.replace('0.0','0').replace('0\n','0.00000000001\n',1),t)
   self.assertEqual(z['status'],'substantive')
  z=self.c('n\n9007199254740993\n','n\n9007199254740992\n')
  self.assertEqual(z['max_abs_diff'],1.0)
 def test_float(self):
  for x,y in [('0.123','0.123000000001'),('0.94','0.94000000101')]:
   z=self.c('n,value\n1,'+x+'\n','n,value\n1,'+y+'\n')
   self.assertTrue(z['numeric_only'])
   self.assertEqual(z['different_rows'],1)
   self.assertEqual(z['changed_columns'],['value'])
  z=self.c('n,value\n1,0.02\n','n,value\n1,0.3\n')
  self.assertEqual(z['status'],'substantive')
 def test_fuzzy(self):
  z=self.c('n,val\n2,1e-11\n3,0.4\n','n,val\n2,-1e-11\n3,0.4\n')
  self.assertTrue(z['numeric_only']);self.assertEqual(z['n_sign_changes'],1)
 def test_hash(self):
  for name,k,yes in [('actg_split.csv','score_hash',True),('predictions.sha.csv','sha256',True),('training.csv','genes_hash',False)]:
   tpl=k+',value\n'
   z=self.c(tpl+'a'*64+',0.1\n',tpl+'b'*64+',0.1\n',name)
   self.assertEqual(z['hash_only'],yes)
   self.assertFalse(z['numeric_only'])
   z=self.c(tpl+'a'*64+',0.100000000001\n',tpl+'b'*64+',0.1\n',name)
   self.assertEqual(z['hash_and_numeric_only'],yes)
   self.assertFalse(z['numeric_only'])
   self.assertNotIn('a'*64,str(z))
  z=self.c('a'*64+'  scores\n','f'*64+'  scores\n','scores.sha')
  self.assertTrue(z['hash_only'])
  self.assertFalse(self.c('a'*64+'  unknown\n','f'*64+'  scores\n','scores.sha')['hash_only'])
 def test_nan(self):
  for x in ('NaN','inf','-inf','','1e999999','-2.0','?','not numeric'):
   z=self.c('n,y\n1,'+x+'\n','n,y\n1,1.25\n');self.assertEqual(z['status'],'substantive')
 def test_structure(self):
  for s in ['n,b\n1,foo\n','i,unknown\n3,4\n','n,b\n1,2,3\n2,2\n','n,b\n1,2\n3,4\n5,6\n']:
   z=self.c(s,'n,b\n1,2\n3,4\n')
   self.assertEqual(z['status'],'structure');self.assertNotIn('unknown',str(z));self.assertNotIn('foo',str(z))
 def test_json(self):
  for x,y,c in [('{"secret":3}','{"cols":2}','structure'),('{"cols":false}','{"cols":0}','substantive'),('{"cols":1}','{"cols":true}','substantive'),('[1,0.700000000001]','[1,0.7]','numeric_only'),('{"cols":"0.2"}','{"cols":0.2}','structure'),('{"cols":2.00000000001}','{"cols":2}','substantive'),('{"cols":[["secret"]]}','{"cols":[["s"]]}','substantive'),('[{"s":0.2,"s":0.5}]','[{"s":0.5}]','unreadable')]:
   z=self.c(x,y,'t.json')
   self.assertEqual(z['status'],c)
   self.assertNotIn('secret',str(z))
if __name__=='__main__':unittest.main()
