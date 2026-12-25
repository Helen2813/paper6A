from pathlib import Path
import os
folder=Path(__file__).resolve().parent
s=(folder/'direct.cpp').read_text().split('  // Prefix bound')[0]
s=s.replace('int solve82','int tight82').replace('int lower,int higher','int k,int mode,int cut').replace('ll*att,ll*bound,int*dates,int*info','ll*answer')
s=s.replace('  att[0]=bound[0]=base;','  if(k==0){answer[0]=base;return m;}')
(Path(os.environ['A82_PRIVATE'])/'tight.cpp').write_text(s+(folder/'tight.in').read_text())
