import csv, re, pathlib, sys, subprocess, hashlib
P=pathlib.Path
P("local").mkdir(exist_ok=True)
w=open("local/design.tsv","w")
tab=csv.writer(w,delimiter="\t",lineterminator="\n")
tab.writerow(["id","gsm","label","arm"])
for i,n,p in [(128682,44,'GPL21697'),(109142,226,'GPL16791')]:
    f=P(f"local/{i}.txt")
    if not f.exists():
        subprocess.run(["curl","-fsSL","--max-time","180","--retry","1","-o",str(f),f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE{i}&targ=gsm&form=text&view=brief"],check=True)
    d=f.read_text().split("^SAMPLE = ")[1:]
    assert len(d)==n
    titles=set()
    for r in d:
        g=r.splitlines()[0]
        assert "!Sample_platform_id = "+p in r and "!Sample_geo_accession = "+g in r
        title=re.search(r"!Sample_title = (.+)",r)[1]
        assert title not in titles
        titles.add(title)
        if i==128682:
            label=re.search(r"!Sample_description = ((?:N|R|UC)_\d+)",r)[1]
            status=re.search(r"disease status: (.+)",r)[1]
            arm={"Healthy":"control","Remission":"skip","Ulcerative colitis":"case"}[status]
            assert label.split('_')[0]=={"case":"UC","control":"N","skip":"R"}[arm]
        else:
            label=g
            status=re.search(r" = diagnosis: (.+)",r)[1]
            arm={"Control":"control","Ulcerative Colitis":"case"}[status]
            if arm=="case":assert int(re.search(r"pucai: (\d+)",r)[1])>=10
        tab.writerow(["GSE"+str(i),g,label,arm])
w.close()
if P("samples.tsv").exists():assert P("local/design.tsv").read_bytes()==P("samples.tsv").read_bytes()
