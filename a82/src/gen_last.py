from pathlib import Path
import os
w=Path(os.environ['A82_PRIVATE'])
s=(w/'tight.cpp').read_text()
s=s.replace('int tight82','int subsets82').replace('ll*answer){','ll*answer,int*sets,int maxsets){')
s=s.replace('  int vis=0;', '''  int vis=0, size=0; V chosen;
  auto save=[&](int last){
   if(size>=maxsets)return false;
   V all=chosen;
   all.insert(all.end(),ord.begin()+last,ord.end());
   assert(int(all.size())==k);copy(all.begin(),all.end(),sets+size*k);
   size++;return true;
  };''')
s=s.replace('if(!r){hi=max(hi,fixed);return fixed<cut;}','if(!r){hi=max(hi,fixed);return fixed<cut || save(m);}')
s=s.replace('if(b<cut || r==1){hi=max(hi,b);return b<cut;}','if(b<cut){hi=max(hi,b);return true;}').replace('if(b<cut || r==n){hi=max(hi,b);return b<cut;}','if(b<cut || r==n){hi=max(hi,b);return b<cut || save(from);}')
s=s.replace('answer[2]=vis>limit;','answer[2]=vis>limit;answer[3]=size;')
s=s.replace('bool ok=walk(from+1,r-1,fixed+gain[i]);','chosen.push_back(i);bool ok=walk(from+1,r-1,fixed+gain[i]);chosen.pop_back();')
(w/'last.cpp').write_text(s)
