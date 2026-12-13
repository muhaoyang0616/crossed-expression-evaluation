"""Retrieve public GEO data or verify an existing local/raw cache."""
import csv, hashlib, pathlib, subprocess, time, sys
dest=pathlib.Path('local/raw')
dest.mkdir(parents=True,exist_ok=True)
verify='--verify-only' in sys.argv
with open('files.tsv') as f:
    files=list(csv.DictReader(f,delimiter='\t'))
def check(path,entry):
    if path.stat().st_size!=int(entry['bytes']) or hashlib.sha256(path.read_bytes()).hexdigest()!=entry['sha256']:
        raise ValueError('Size or hash differs: '+path.name)
for entry in files:
    p=dest/entry['file']
    if not p.exists() and not verify:
        if not entry['url'].startswith('https://ftp.ncbi.nlm.nih.gov/geo/'):
            raise ValueError('Unexpected host')
        part=p.with_suffix('.part')
        subprocess.run(['curl','--fail','--silent','--show-error','--location','--max-time','600','--retry','1','-o',str(part),entry['url']],check=True)
        check(part,entry)
        part.replace(p)
        time.sleep(0.5)
    check(p,entry)
print('Verified',len(files),'compressed GEO files')
