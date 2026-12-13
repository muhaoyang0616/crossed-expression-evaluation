import requests,tarfile,io,hashlib,csv
from pathlib import Path
cache=Path('local/raw')
d={r['uuid']:r for r in csv.DictReader(open('manifest.tsv'),delimiter='\t') if not (cache/r['uuid']).exists()}
if d:
 print(len(d),flush=True)
 r=requests.post('https://api.gdc.cancer.gov/data',json={'ids':list(d)},timeout=200)
 r.raise_for_status()
 with tarfile.open(fileobj=io.BytesIO(r.content),mode='r:*') as t:
  for m in t:
   uid=m.name.split('/')[0]
   if uid in d and m.name.endswith('.tsv'):
    b=t.extractfile(m).read()
    assert hashlib.md5(b).hexdigest()==d[uid]['md5']
    (cache/uid).write_bytes(b)
    print('OK',uid)
