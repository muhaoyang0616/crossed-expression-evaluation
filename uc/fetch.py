from pathlib import Path
import hashlib,subprocess
files={
 'series/GSE128nnn/GSE128682/suppl/GSE128682_raw_counts.tab.gz':'ad14731af6f172c82d15e190b2c88b7e3642cc3e29a62485f4b7ba3457d527db',
 'rnaseq_counts/GSE109nnn/GSE109142_raw_counts_GRCh38.p13_NCBI.tsv.gz':'5c45b213bdee248f203229fc5aa0db5d7d41bad5c60a8b78fd22f57693d671d8'}
Path('local').mkdir(exist_ok=True)
for remote,digest in files.items():
    f=Path('local')/Path(remote).name
    part=f.with_suffix('.part')
    if not f.exists():
        subprocess.run(['curl','-fsSL','--max-time','240','--retry','1','-o',str(part),'https://ftp.ncbi.nlm.nih.gov/geo/'+remote],check=True)
        assert hashlib.sha256(part.read_bytes()).hexdigest()==digest
        part.replace(f)
    assert hashlib.sha256(f.read_bytes()).hexdigest()==digest
    print(f.name,digest)
