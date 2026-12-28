"""A88 foreground coordinator. Run with the pinned release extracted by P6_A88_MAC_R05.py."""
import argparse, csv, fcntl, hashlib, json, os, platform, shutil, signal, subprocess as sp
import sys, threading, time, traceback, zipfile, tempfile, re
from concurrent.futures import ThreadPoolExecutor,as_completed
from datetime import datetime, timezone
from pathlib import Path
from expected import artifacts, pairs, PHASES, TUMOURS
from compare88 import compare
import reuse, summary04
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
RC3='afd31e69d43cf79adbc7ce79a420493e3a29cf69'
RUN='P6_A88_MAC_R01'
CODE_NAMES=dict(build='Сборка C++',offline='Технические проверки',actg='ACTG 175 · 10 разбиений',rot_fit='Rotterdam · прогнозы',rot='Rotterdam · границы и KM',tcga_data='TCGA · матрицы и контроль качества',tcga_fit='TCGA · модели, разделение и тесты утечки',tcga_eval='TCGA · четыре горизонта',mask='A79 · 172 800 сравнений',multi='A80 · три модели',study='A82 · 1 728 задач',refine='A82 · уточнения',last='A82 · финальные таблицы',audit='A83 · проверка доказанных порогов')
DEPS=dict(build=[],offline=['build'],actg=['offline'],rot_fit=['offline'],rot=['rot_fit'],tcga_data=['offline'],tcga_fit=['tcga_data'],tcga_eval=['tcga_fit'],mask=['tcga_eval'],multi=['mask'],study=['multi','rot'],refine=['study'],last=['refine'],audit=['last'])
LOCKS={'actg':['speff2trial_1.0.5.tar.gz'],'rot_fit':['rotterdam.csv'],'tcga_data':['cdr.xlsx']+[k+'.tsv' for k in TUMOURS]}
NOW=lambda:datetime.now(timezone.utc).isoformat(timespec='seconds')
def sha(f):
 h=hashlib.sha256()
 with Path(f).open('rb') as stream:
  for b in iter(lambda:stream.read(2**20),b''):h.update(b)
 return h.hexdigest()
def sig(x):return hashlib.sha256(json.dumps(x,sort_keys=True).encode()).hexdigest()
def atomic(p,d):
 t=p.with_name('.'+p.name+'.tmp')
 t.write_text(json.dumps(d,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
 os.replace(t,p)
def validate(p):
 manifest=p/'SHA256SUMS'
 for line in manifest.read_text().splitlines():
  h,n=line.split('  ',1)
  if (p/n).is_symlink() or sha(p/n)!=h:raise RuntimeError('Нарушена целостность '+n)
def emit(txt):
 print(txt,flush=True)
 if LOG:
  with LOG.open('a') as f:print(txt,file=f)
def execute(argv,cwd=None,env=None,loud=True):
 argv=list(map(str,argv))
 if env is None:env=ENV
 with LOG.open('a',encoding='utf8') as log:
  proc=sp.Popen(argv,cwd=cwd,env=env,stdout=sp.PIPE,stderr=sp.STDOUT,text=True,errors='replace',start_new_session=True)
  def read():
   for line in proc.stdout:
    log.write(line);log.flush()
    if loud:print('  '+line.rstrip(),flush=True)
  t=threading.Thread(target=read,daemon=True);t.start()
  start=time.monotonic()
  try:
   while True:
    try:rc=proc.wait(25);break
    except sp.TimeoutExpired:emit('  · '+phase+' выполняется, '+str(int(time.monotonic()-start))+' с')
  except BaseException:
   try:os.killpg(proc.pid,signal.SIGTERM)
   except ProcessLookupError:pass
   try:proc.wait(6)
   except sp.TimeoutExpired:
    os.killpg(proc.pid,signal.SIGKILL);proc.wait()
   raise
  finally:t.join(timeout=6)
  if rc:raise RuntimeError('Ошибка процесса '+Path(argv[0]).name+', код '+str(rc))
def show(argv,env=None):
 try:return sp.check_output(list(map(str,argv)),env=ENV if env is None else env,stderr=sp.PIPE,text=True,errors='replace').strip()
 except sp.CalledProcessError as exc:
  if exc.stderr:
   with LOG.open('a',encoding='utf8') as f:print(exc.stderr,file=f)
  raise
def install():
 # Mac Python from uv, Homebrew or an existing interpreter. Do not activate/modify the user's venv.
 global phase
 phase='python'
 emit('Подготовка отдельного Python 3.12')
 v=home/'venv';py=v/'bin/python3'
 def valid(q):
  try:return show([q,'-I','-c','import sys;print(sys.version_info[:2]==(3,12))'])=='True'
  except (OSError,sp.SubprocessError):return False
 if not valid(py):
  candidates=[sys.executable,shutil.which('python3.12',path=ENV['PATH'])]
  candidates+=list(sorted((Path.home()/'.local/share/uv/python').glob('cpython-3.12.*/bin/python3'),reverse=True))
  base=next((x for x in candidates if x and valid(x)),None)
  if not base:
   uv=shutil.which('uv',path=ENV['PATH'])
   if not uv:
    emit('Ставлю uv локально, без системных изменений')
    execute([sys.executable,'-m','venv',home/'tools'])
    execute([home/'tools/bin/python3','-m','pip','install','--only-binary=:all:','uv'])
    uv=home/'tools/bin/uv'
   execute([uv,'python','install','3.12.16','--no-bin'])
   base=show([uv,'python','find','--managed-python','3.12.16'])
  execute([base,'-m','venv',v])
 ENV['PATH']=str(home/'bin')+os.pathsep+str(v/'bin')+os.pathsep+ENV['PATH']
 ENV.update(VIRTUAL_ENV=str(v),CXX='g++',CC='gcc')
 phase='compiler'
 state['python']=show([py,'-V'])
 state['cpu']=platform.machine()
 state['current']=phase;report()
 try:
  execute([py,'-B',HERE/'port/configure.py',home/'bin'])
 finally:
  meta=home/'bin/apple.json'
  if sys.platform=='darwin' and meta.exists():
   info=json.loads(meta.read_text())
   state['apple_probe']={k:info[k] for k in ('version','source','strategy','available','attempts','failed') if k in info}
 if sys.platform=='darwin':
  ENV['SDKROOT']=info['sdk']
  if info['developer']:ENV['DEVELOPER_DIR']=info['developer']
  ENV['CC']=str(Path(info['compiler']).with_name('clang'))
  ENV['ARCHFLAGS']='-arch '+platform.machine()
  if not Path(ENV['CC']).is_file():ENV['CC']='/usr/bin/clang'
  # All native C++ callers (including setuptools) use the validated adapter.
  if not (home/'bin/g++').samefile(shutil.which('g++',path=ENV['PATH'])):raise RuntimeError('Wrong C++ driver')

 if not shutil.which('g++',path=ENV['PATH']):raise RuntimeError('Нужен компилятор C++17')
 state['compiler']=show(['g++','--version']).splitlines()[0][:150]
 build_id=sig([sha(frozen/'requirements.txt'),show([py,'-V']),str(py.resolve()),show(['g++','--version']),platform.machine(),os_version,RC3,
               sha(HERE/'port/configure.py'),sha(HERE/'port/apple.py'),sha(meta) if sys.platform=='darwin' else None])
 phase='wheel';state['current']=phase;report()
 marker=home/'setup.json'
 if not marker.exists() or json.loads(marker.read_text()).get('id')!=build_id or not (v/'bin/pip').exists():
  execute([py,'-m','pip','install','--only-binary=:all:','--no-input','--disable-pip-version-check','-r',frozen/'requirements.txt','setuptools==84.2.1','wheel>=0.43'])
  with tempfile.TemporaryDirectory(dir=home) as temp:
   d=Path(temp)/'pkg';shutil.copytree(frozen,d)
   execute([py,'-m','pip','install','--no-input','--no-deps','--no-build-isolation','--force-reinstall','--disable-pip-version-check',d])
  atomic(marker,{'id':build_id})
 execute([py,'-m','pip','check'])
 pk=json.loads(show([py,'-I','-c','import importlib.metadata as m,json;print(json.dumps({n:m.version(n) for n in ["numpy","scipy","pandas","matplotlib","openpyxl","jointc84","setuptools","wheel"]}))']))
 for line in (frozen/'requirements.txt').read_text().splitlines()+['jointc84==0.1.0rc3']:
  k,w=line.split('==')
  if pk[k]!=w:raise RuntimeError('Версия '+k+' не совпала')
 state['versions']=pk
 phase='API'
 execute([py,'-B',HERE/'port/test_apple.py'],cwd=BASE)
 for f in ['api.py','test_score_range.py','test_inputs.py']:execute([py,'-B',frozen/'tests'/f],cwd=frozen)
 execute([py,'-B',HERE/'test_compare88.py'],cwd=BASE)
 execute([py,'-B',HERE/'test_vectors.py'],cwd=BASE)
 state['api']='PASS'
 return tuple(sig([build_id,pk,h,sha(frozen/'SHA256SUMS'),args.strict_only]) for h in (reuse.R04,reuse.R03))
def getfile(name):
 row=urls[name];p=cache/name;h=row['expected_sha256']
 def good(f):return f.is_file() and not f.is_symlink() and sha(f)==h
 if good(p):return name,'cached'
 tmp=cache/(name+'.part')
 if tmp.exists() or tmp.is_symlink():tmp.unlink()
 if args.inputs:
  f=args.inputs.expanduser().resolve()/name
  if f.exists():
   if not good(f):raise ValueError('Локальный файл не соответствует SHA-256: '+name)
   shutil.copyfile(f,tmp)
 if not tmp.exists():
  links=[row['pinned_source_url']]
  if name.startswith('speff2trial'):
   links+=['https://cloud.r-project.org/src/contrib/'+name,'https://cran.r-project.org/src/contrib/Archive/speff2trial/'+name]
  for url in links:
   cmd=['curl','-q','--fail','--silent','--show-error','--location','--proto','=https','--proto-redir','=https','--retry','2','--connect-timeout','20','--max-time','600','--output',str(tmp),url]
   child=sp.Popen(cmd,env=ENV,stdout=sp.DEVNULL,stderr=sp.PIPE)
   try:_,err=child.communicate()
   finally:
    if child.poll() is None:child.terminate();child.wait()
   if not child.returncode and good(tmp):break
   if tmp.exists():tmp.unlink()
   with LOG.open('ab') as out:out.write(err)
 if not good(tmp):raise ValueError('Не удалось получить проверенную копию '+name)
 os.replace(tmp,p)
 return name,'verified'
def inputs(ph):
 files=LOCKS.get(ph,[])
 if not files:return
 emit('Входные файлы · '+str(len(files)))
 with ThreadPoolExecutor(max_workers=3) as pool:
  jobs={pool.submit(getfile,x):x for x in files}; failures=[]
  while jobs:
   from concurrent.futures import wait,FIRST_COMPLETED
   done,_=wait(jobs,timeout=25,return_when=FIRST_COMPLETED)
   if not done:emit('  · загружаются '+', '.join(jobs.values()))
   for job in done:
    n=jobs.pop(job)
    try:name,source=job.result()
    except Exception:failures.append(n);emit('  !! '+n+' / загрузка или SHA-256');continue
    emit('  ✓ '+name+' · '+source)
    state['input_sha256'][n]=urls[n]['expected_sha256']
  if failures:raise RuntimeError('Не прошли проверку '+', '.join(failures))
def file_seals(ph):
 items=artifacts(ph,ENV)
 return {str(p.relative_to(jobdir)):sha(p) for p in items if not p.is_symlink() and p.is_file()} if all(p.is_file() and not p.is_symlink() for p in items) else None
def check_pairs(ph):
 results=[]
 for a,e in pairs(ph,ENV):
  rel=e.relative_to(Path(ENV['ROOT']));e=frozen/rel
  c=compare(a,e);c['reference']=str(rel);c['expected_sha256']=sha(e);c['actual_sha256']=sha(a) if a.is_file() else ''
  if str(rel) in summary04.KEYS:
   try:c['decisions']=summary04.decisions(a,e,str(rel))
   except (ValueError,KeyError,TypeError,ArithmeticError,csv.Error,OSError):c['decisions']={'aligned':False}
  results.append(c)
 return results
def report():
 items=[r for p in state['phases'].values() for r in p.get('checks',[])]
 state['targets_replayed']=len(items);state['matched_bytes']=sum(r['equal'] for r in items)
 state['matched_csv']=sum(r['equal'] and r['reference'].endswith('.csv') for r in items)
 atomic(home/'STATUS.json',state)
def emit_review():
 report()
 q=summary04.accounting(state)
 state['post_R03']=q
 if state['phases'].get('tcga_fit',{}).get('posthoc_outcome_audit'):
  emit('  Отдельная проверка R05 · R04 DRIFT. Проверено файлов %d/52'%state['targets_replayed'])
 report()
 emit("R05 · дополнительные проверки · векторы %d/126 · остальные эталоны %d/%d из 48"%(q['vectors_checked'],q['other_exact'],q['other_checked']))
 for k,v in q['decisions'].items():
  emit('  '+k+' · '+('изменения в %d из %d строк по выбранным полям'%(v['changed_rows'],v['rows']) if v.get('aligned') else 'строки не сопоставлены'))
 dst=Path.home()/'Downloads'
 if not dst.is_dir():dst=home
 path=dst/('P6_A88_R05_REVIEW_'+state['verdict']+'_'+datetime.now().strftime('%Y%m%d_%H%M%S')+'_'+os.urandom(3).hex()+'.zip')
 # No logs, archives, files, raw values, exception payloads or environment dumps.
 lines=['A88 • '+state['verdict'],state['start_utc'],state['source_commit'],'RC3 '+RC3, 'System '+state['system'],
        'Exact comparisons %i/52, checked %i/52, exact CSV %i/37'%(state['matched_bytes'],state['targets_replayed'],state['matched_csv'])]
 if 'apple_probe' in state:lines.append('macOS toolchain '+json.dumps(state['apple_probe']))
 for k,v in state['phases'].items():
  lines.append(k+' '+v['status'])
  lines.extend('  '+r['reference']+' '+r['status'] for r in v.get('checks',[]) if not r['equal'])
 lines.append("RC3 "+state.get('rc3','INCOMPLETE')+" / A87 & graphics "+state.get('supplement','NOT_RUN'))
 if 'failed_stage' in state:lines.append('Failed at '+state['failed_stage'])
 if state['phases'].get('tcga_fit',{}).get('posthoc_outcome_audit'):
  lines.append('R04 DRIFT retained. Post hoc downstream diagnostics only.')
 lines.append('Post-R03 accounting only '+json.dumps(q,sort_keys=True))
 lines.append('No patient data or local paths. Supplemental comparisons never pass RC3.')
 with zipfile.ZipFile(path,'x',zipfile.ZIP_DEFLATED) as z:
  z.writestr('REPORT.txt','\n'.join(lines)+'\n')
  z.writestr('STATUS.json',json.dumps(state,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
 emit('REVIEW ZIP '+str(path))
def gate(m):
 return json.loads(show([py,'-B',HERE/'diagnostic.py','check',m]))
def phase_run(ph,i):
 global phase
 phase=ph
 emit('\n['+str(i)+'/'+str(len(PHASES))+'] '+CODE_NAMES[ph])
 blockers=[a for a in DEPS[ph] if not ready.get(a)]
 if blockers:
  state['phases'][ph]={'status':'BLOCKED','depends_on':blockers}
  emit('  Пропуск до устранения ошибки в '+', '.join(blockers))
  return
 key=sig([old_identity if ph in reuse.REUSE else identity,ph,[seals[p] for p in DEPS[ph]]])
 flag=stamps/(ph+'.json')
 if ph in reuse.REUSE and not flag.exists() and reuse.import_stage(ph,ENV,old_identity,jobdir,key,artifacts,atomic,sha,stamps):
  emit('  Проверены и скопированы файлы R03')
  state.setdefault('copied_r03',[]).append(ph)
 doc={}
 if flag.is_file():
  try:doc=json.loads(flag.read_text())
  except ValueError:pass
 reused=False
 if doc.get('key')==key and doc.get('artifacts'):
  emit('  Проверка файлов контрольной точки…')
  reused=doc['artifacts']==file_seals(ph)
 inputs(ph)
 modes=[]
 if ph in ('rot','study','refine','last','audit') and 'rot' in changes:modes+=['rot']
 if ph=='tcga_fit' and 'matrix' in changes:modes+=['matrix']
 if ph in ('mask','multi','study','refine','last','audit') and 'tcga' in changes:modes+=['tcga']
 prior=any(state['phases'][p]['status']=='DIAGNOSTIC' for p in DEPS[ph])
 start=time.monotonic()
 if not reused:
  flag.unlink(missing_ok=True)
  # Individual atomic A79 chunks are resumable only under the same parent signatures.
  if ph=='mask':
   chunks=Path(ENV['WORK'])/'chunks';mfile=stamps/'mask-live.json'
   if chunks.exists() and (not mfile.exists() or mfile.read_text()!=key):
    chunks.rename(chunks.with_name('chunks.old.'+os.urandom(4).hex()))
   mfile.write_text(key)
  # Nothing in the user's repo is a compute target.
  for a,b in pairs(ph,ENV):
   if a.is_file() and not a.is_symlink():a.unlink()
  if ph=='build':
   for d in (Path(ENV['ROOT']),Path(ENV['WORK'])/'weighted'):
    if d.exists():d.rename(d.with_name(d.name+'.prior.'+os.urandom(4).hex()))
   Path(ENV['ROOT']).mkdir(exist_ok=True)
  if ph in ('tcga_fit','actg'):
   d=Path(ENV['WORK'])/('tcga71' if ph=='tcga_fit' else 'actg72')
   if d.exists():d.rename(d.with_name(d.name+'.prior.'+os.urandom(4).hex()))
  env=ENV.copy()
  with tempfile.TemporaryDirectory(dir=home) as u:
   if modes:
    emit('  Только диагностика переносимости · исходное расхождение сохранено: '+', '.join(modes))
    temp=jobdir/('diagnosis-'+os.urandom(7).hex())
    execute([py,'-B',HERE/'diagnostic.py',temp,*modes],env=env)
    env['ROOT']=str(temp)
   try:execute(['/bin/bash',HERE/'replay.sh',ph],cwd=frozen,env=env)
   finally:
    if modes and temp.is_dir() and (temp/'NOT_RC3_PASS').is_file():shutil.rmtree(temp)
  files=file_seals(ph)
  if not files:raise RuntimeError('Нет обязательного артефакта '+ph)
 else:files=doc['artifacts']
 checks=check_pairs(ph)
 mismatch=[r for r in checks if not r['equal']]
 meta={'resumed':reused,'seconds':round(time.monotonic()-start,3),'checks':checks,'mode_bindings':modes}
 meta['status']='CHECKING'
 state['phases'][ph]=meta
 if ph in ('actg','tcga_eval'):
  what='actg' if ph=='actg' else 'median'
  emit('  Сверка ACTG по полным векторам' if ph=='actg' else '  Сверка групп A79 по медиане')
  meta['vector_checks' if ph=='actg' else 'median_check']=json.loads(show([py,'-B',HERE/'vectors.py',what,jobdir]))
 tag={'tcga_data':'matrix','tcga_fit':'tcga','rot_fit':'rot'}.get(ph)
 status='DIAGNOSTIC' if prior or mismatch or modes else 'PASS'
 if tag:
  v=gate(tag);meta['fingerprints']=v
  if not v['exact']:
   changes.add(tag)
   emit('  RC3 отличается ('+tag+'). '+json.dumps({k:t for k,t in v.items() if k!='verification'}))
   original=reuse.allowed(tag,v)
   meta['r04_diagnostic_gate']=bool(original)
   status='DIAGNOSTIC' if original else 'DRIFT'
   if tag=='tcga':
    ENV['A88_LOCAL_SEAL']=sha(Path(ENV['WORK'])/'tcga71/outputs/predictions.sha.csv')
    previous=home/'STATUS-before-R05.json'
    if previous.is_file():
     try:
      old=json.loads(previous.read_text())
      if old.get('source_commit')=='0436711887b7a23e4d43e3c5d887085f8357ec20':
       hashes=[r['actual_sha256'] for r in old['phases']['tcga_fit']['checks'] if r['reference']=='a71/outputs/predictions.sha.csv']
       if len(hashes)==1:meta['same_seals_as_R04']=hashes[0]==ENV['A88_LOCAL_SEAL']
     except (KeyError,TypeError,ValueError,AttributeError):pass
    if not v['training_exact']:status='DRIFT'
    if not original and not args.strict_only and reuse.forensic(tag,v):
     meta['posthoc_outcome_audit']=True
     status='DIAGNOSTIC'
     emit('  R04 DRIFT сохранён. Отдельная проверка последствий для таблиц. Строгий статус остаётся HOLD.')
  if v['exact'] and not reuse.allowed(tag,v):status='DRIFT'
 if ph=='tcga_eval' and not meta['median_check']['matched']:status='DRIFT'
 u=meta.get('vector_checks') or meta.get('fingerprints',{}).get('verification')
 if u:
  emit('  Сверено %d векторов · порядок %s · порядок разностей %s · верхняя граница |Δ| %s'%(u['vectors'],u['match_order'],u['match_gaps'],u['upper']))
  if not all(u[k] for k in ('match_ids','match_order','all_bounded','match_gaps')) and status=='PASS':status='DIAGNOSTIC'
 if ph=='offline' and mismatch:status='DRIFT'
 if mismatch and ph in ['tcga_fit','rot_fit'] and any(r['status'] not in ('formatting_only','numeric_only','hash_only','hash_and_numeric_only') for r in mismatch):
  status='DRIFT'
 if status=='DIAGNOSTIC' and args.strict_only:status='DRIFT'
 meta['status']=status
 ready[ph]=status in ('PASS','DIAGNOSTIC')
 # A strict failure is never a passing checkpoint.
 seals[ph]=sig([key,files,status])
 if ready[ph]:atomic(flag,{'key':key,'artifacts':files,'status':status})
 emit('  '+status+' · '+('из контрольной точки' if reused else str(meta['seconds'])+' с')+' · точных файлов '+str(len(checks)-len(mismatch))+'/'+str(len(checks)))
 for c in mismatch:emit('  ! '+c['reference']+' · '+c['status'])
def main():
 global phase,LOG,home,jobdir,stamps,cache,frozen,ENV,state,args,py,identity,old_identity,ready,seals,changes,urls,os_version
 if not __debug__:raise RuntimeError('Use python3 without -O')
 os.umask(0o077)
 ap=argparse.ArgumentParser(description='A88. No unattended uploads.')
 ap.add_argument('--offline',action='store_true',help='Only API and offline tests (requires available Python dependencies)')
 ap.add_argument('--strict-only',action='store_true',help='No secondary cross-platform diagnostic if a checksum differs')
 ap.add_argument('--workers',type=int,default=min(4,max(1,(os.cpu_count() or 2)//2)),choices=range(1,9))
 ap.add_argument('--inputs',type=Path,help='Optional flat folder of private downloads')
 ap.add_argument('--status',action='store_true')
 args=ap.parse_args()
 if not os.getenv('A88_PRIVATE'):raise SystemExit('Start with the self-extracting A88 script.')
 home=Path(os.environ['A88_PRIVATE']).resolve()
 frozen=home/'frozen';cache=home/'downloads';phase='start';LOG=home/'run.log'
 if args.status:
  if (home/'STATUS.json').exists():
   s=json.loads((home/'STATUS.json').read_text())
   print(s['verdict'],s.get('current',''),s.get('matched_bytes',0),'/ 52')
   for n,m in s['phases'].items():print(n,m['status'])
  else:print('Первая проверка ещё не запущена.')
  return 0
 os_version=platform.mac_ver()[0] if sys.platform=='darwin' else platform.release()
 state={'system':platform.system()+' '+os_version,'start_utc':NOW(),'tag':'v0.1.0rc3','commit':RC3,
        'source_commit':os.environ['A88_RELEASE'],'verdict':'RUNNING','phases':{},'input_sha256':{},
        'strict_only':args.strict_only,'workers':args.workers,'offline':args.offline,'api':'NOT_RUN'}
 ready={};seals={};changes=set()
 urls={r['file']:r for r in csv.DictReader((HERE/'inputs.tsv').open(),delimiter='\t')}
 ENV=os.environ.copy()
 for k in ('CPATH','CPLUS_INCLUDE_PATH','C_INCLUDE_PATH','LIBRARY_PATH','OBJC_INCLUDE_PATH','BASH_ENV','LDSHARED','LDCXXSHARED','PYTHONOPTIMIZE','PYTHONPATH','PYTHONHOME','VIRTUAL_ENV','CONDA_PREFIX','ONLY_ROT','PYTHONSTARTUP','PIP_TARGET','PIP_PREFIX','PIP_USER','__PYVENV_LAUNCHER__','CFLAGS','CPPFLAGS','LDFLAGS','CXXFLAGS','ARCHFLAGS','SDKROOT','MACOSX_DEPLOYMENT_TARGET','DYLD_LIBRARY_PATH','DYLD_INSERT_LIBRARIES'):
  ENV.pop(k,None)
 ENV.update(PYTHONDONTWRITEBYTECODE='1',PYTHONNOUSERSITE='1',PYTHONUNBUFFERED='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',NUMEXPR_NUM_THREADS='1',P6_WORKERS=str(args.workers),A71_WORKERS=str(min(3,args.workers)),DATA_DIR=str(cache),TCGA_DIR=str(cache),PIP_DISABLE_PIP_VERSION_CHECK='1')
 ENV['PATH']+=os.pathsep+os.pathsep.join([str(Path.home()/'.local/bin'),'/opt/homebrew/bin','/usr/local/bin','/usr/bin','/bin'])
 phase='integrity'
 try:
  prev=home/'STATUS.json'
  if prev.is_file() and not prev.is_symlink() and not (home/'STATUS-before-R05.json').exists():
   shutil.copy2(prev,home/'STATUS-before-R05.json')
  report()
  validate(BASE);validate(frozen)
  emit('Оригинал RC3 проверен · '+RC3[:12]+'. Приватные данные и журнал остаются в '+str(home))
  cache.mkdir(exist_ok=True)
  py=home/'venv/bin/python3'
  identity,old_identity=install()
  jobdir=home/('job-'+identity[:14]);jobdir.mkdir(exist_ok=True)
  stamps=jobdir/'stamps';stamps.mkdir(exist_ok=True)
  for k,n in dict(ROOT='src',WORK='work',A82_PRIVATE='build',A71_PRIVATE='held',A71_IN='in').items():
   f=jobdir/n;f.mkdir(exist_ok=True);ENV[k]=str(f)
  emit('Рабочая папка '+str(jobdir))
  for i,ph in enumerate(PHASES,1):
   if args.offline and i>2:break
   state['current']=ph;report()
   try:phase_run(ph,i)
   except Exception as err:
    with LOG.open('a') as f:traceback.print_exc(file=f)
    ready[ph]=False
    state['phases'].setdefault(ph,{}).update(status='ERROR',error_kind=type(err).__name__)
    emit('  HOLD · '+ph+' · '+str(err)+'. Независимые этапы продолжатся.')
   report()
  validate(frozen);validate(BASE)
  if args.offline and all(v['status']=='PASS' for v in state['phases'].values()):state['verdict']='OFFLINE'
  elif (len(state['phases'])==14 and state['matched_bytes']==52 and state['matched_csv']==37 and len(state['input_sha256'])==12 and all(v['status']=='PASS' for v in state['phases'].values())):state['verdict']='PASS'
  else:state['verdict']='HOLD'
  state['rc3']=state['verdict']
  if state['rc3']=='PASS' or (not args.strict_only and summary04.accounting(state)['complete']):
   phase='figures';state['current']=phase;state['supplement']='RUNNING';state['verdict']='RUNNING';report()
   emit('Проверены все 52 файла RC3. Восстанавливаю рисунки, таблицы и 12 интервалов A87.')
   out=Path(tempfile.mkdtemp(prefix='figures-',dir=home))/'rebuilt'
   with tempfile.TemporaryDirectory(dir=home) as scratch:
    base=BASE
    if 'rot' in changes:
     current=gate('rot')
     if current!=state['phases']['rot_fit']['fingerprints'] or not reuse.allowed('rot',current):
      raise ValueError('Rotterdam input changed')
     base=Path(scratch)/'graphics-sandbox'
     shutil.copytree(BASE,base,ignore=shutil.ignore_patterns('.git','__pycache__'))
     shutil.copyfile(Path(ENV['WORK'])/'p81/scores.sha',base/'a79/a81/scores.sha')
     state['a87_local_rotterdam_binding']=True
    execute([py,'-B',base/'a88/graphics.py',out,'--rotterdam',Path(ENV['WORK'])/'rotterdam.csv','--sealed',Path(ENV['WORK'])/'scores81.npz'],cwd=base)
   validate(BASE);validate(frozen)
   for folder,ext,num in [('figures','pdf',6),('tables','tex',4)]:
    if len([f for f in (out/folder).glob('*.'+ext) if f.stat().st_size])!=num:raise RuntimeError('Incomplete '+folder)
   state['supplement']='PASS';state['verdict']=state['rc3']
   emit('A87 PASS · 12 интервалов · 6 рисунков · 4 таблицы')
 except KeyboardInterrupt:
  state['verdict']='PAUSED'
  emit('Остановлено · повторите запуск той же командой.')
 except Exception as err:
  if state.get('supplement')=='RUNNING':state['supplement']='HOLD'
  state['verdict']='HOLD';state['failed_stage']=phase;state['error_kind']=type(err).__name__
  with LOG.open('a') as f:traceback.print_exc(file=f)
  emit('HOLD · '+phase+' · '+str(err))
 state['finished_utc']=NOW();state['current']=''
 emit_review()
 emit('A88 '+state['verdict']+' · совпало '+str(state['matched_bytes'])+'/52 · CSV '+str(state['matched_csv'])+'/37')
 if state['verdict'] in ('HOLD','PAUSED'):emit('Локальная диагностика: '+str(LOG)+' · отправляйте только REVIEW ZIP.')
 return 0 if state['verdict'] in ('PASS','OFFLINE') else 2
if __name__=='__main__':sys.exit(main())
