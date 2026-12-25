"""Re-use the forward witness passes in the archived A72 path.cpp, stop after first strict crossing.
The original path.cpp is never changed. Compile the temporary translation unit under WORK."""
import os
from pathlib import Path
src=(Path(os.environ['ROOT'])/'a72/budget/path.cpp').read_text()
src=src[:src.index(' // Share a fraction')]+src[src.index(' // Keep per-day'):]
src=src[:src.index('  for(int k=m-1;k>=1;k--)')]+' }\n'
src=src.replace('#include <cassert>','#include <cassert>\n#include <functional>\n#include <numeric>')
src=src.replace('int path(', 'int prefix75(').replace('ll*cap){','ll*cap,int*info,int budget){')
src=src.replace('if(!m)return 0;', '''int hit=m+1;
 if(base>0 || !m){info[0]=info[1]=base>0?0:m+1;return m;}
 ''')
src=src.replace('   keep(k);','   keep(k);if(val[k]>0){hit=min(hit,k);break;}if(k>=hit)break;')
src+=(Path(__file__).with_name('tail.cpp.in')).read_text()
(Path(os.environ['WORK'])/'prefix75.cpp').write_text(src)
