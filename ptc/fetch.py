from pathlib import Path
import concurrent.futures,csv,hashlib,subprocess,time
cache=Path('local/raw');cache.mkdir(parents=True,exist_ok=True)
def get(row):
 uid=row['uuid'];p=cache/uid
 if not p.exists():
  stage=cache/(uid+'.part')
  action=subprocess.run(['curl','-fsSL','--connect-timeout','20','--max-time','135','-o',str(stage),'https://api.gdc.cancer.gov/data/'+uid])
  if action.returncode:return 'ERROR '+uid
  if stage.stat().st_size!=int(row['size']) or hashlib.md5(stage.read_bytes()).hexdigest()!=row['md5']:return 'ERROR digest '+uid
  stage.replace(p)
 assert p.stat().st_size==int(row['size']) and hashlib.md5(p.read_bytes()).hexdigest()==row['md5']
 return 'OK '+uid+' '+hashlib.sha256(p.read_bytes()).hexdigest()
rows=list(csv.DictReader(open('manifest.tsv'),delimiter='\t'))
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
 tasks=[]
 for row in rows:
  tasks.append(pool.submit(get,row))
  if not (cache/row['uuid']).exists():time.sleep(.4)
 results=[]
 for f in concurrent.futures.as_completed(tasks):
  s=f.result();print(s,flush=True);results.append(s)
assert len(results)==118 and len(set(s.split()[-1] for s in results if s.startswith('OK ')))==118
