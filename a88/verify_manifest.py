"""Verify all reference comparisons from an original RC3 run.sh all private workspace."""
import sys,json
from pathlib import Path
from expected import PHASES,pairs
from compare88 import compare
p=Path(sys.argv[1]).resolve(); root=Path(__file__).resolve().parents[1]
v={'ROOT':p/'src','WORK':p/'work','A71_PRIVATE':p/'held','A71_IN':p/'inputs','A82_PRIVATE':p/'build'}
rs=[]
for ph in PHASES:
 for actual,e in pairs(ph,v):
  rel=e.relative_to(v['ROOT'])
  if ph in ('actg','tcga_fit','tcga_eval'):actual=e
  ok=compare(actual,root/rel)['equal']
  rs.append((str(rel),ok))
  if not ok:print('MISMATCH',rel)
print('Exact targets:',sum(ok for k,ok in rs),'of',len(rs),'including',sum(k.endswith('.csv') for k,ok in rs),'CSVs')
if len(rs)!=52 or not all(ok for k,ok in rs):raise SystemExit(1)
