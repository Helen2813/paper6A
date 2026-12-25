"""Verify local TCGA expression files, or fetch pinned contents. No patient-level output."""
import argparse, hashlib, json, tempfile, shutil, urllib.request
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.error import HTTPError
EXPECTED=dict((n,h) for h,n in (line.split() for line in (Path(__file__).resolve().parent/'a71/locked/inputs.sha256').read_text().splitlines()))
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def get(n):
 k=n[:-4]
 file=target/n
 if file.is_symlink():return 'SYMLINK'
 if file.exists():
  return 'MATCH' if file.is_file() and sha(file)==EXPECTED[n] else 'LOCAL_MISMATCH'
 if not args.fetch:return 'MISSING'
 url='https://media.githubusercontent.com/media/inodb/datahub/0cc9138746c08b304f8dac92c31983e0ef44af1d/public/'+k+'_tcga_pan_can_atlas_2018/data_mrna_seq_v2_rsem.txt'
 try:
  with tempfile.TemporaryDirectory(dir=target) as tmp:
   p=Path(tmp)/n
   with urllib.request.urlopen(url,timeout=240) as response,p.open('wb') as stream:
    shutil.copyfileobj(response,stream)
   if sha(p)!=EXPECTED[n]:return 'REMOTE_MISMATCH'
   file.hardlink_to(p)
   return 'MATCH'
 except HTTPError as er:return 'HTTP_'+str(er.code)
 except OSError as er:return type(er).__name__
if __name__=='__main__':
 ap=argparse.ArgumentParser()
 ap.add_argument('folder',type=Path)
 ap.add_argument('--fetch',action='store_true')
 args=ap.parse_args()
 target=args.folder.expanduser().resolve()
 if args.fetch:target.mkdir(mode=0o700,parents=True,exist_ok=True)
 with ThreadPoolExecutor(3) as executor:
  result=dict(zip(EXPECTED,executor.map(get,EXPECTED)))
 print(json.dumps(result,indent=2))
 raise SystemExit(0 if all(s=='MATCH' for s in result.values()) else 2)
