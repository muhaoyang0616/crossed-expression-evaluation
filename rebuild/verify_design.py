"""Reconstruct inclusion, donor and arm from public GEO series matrix headers."""
import csv,gzip,re,collections
from pathlib import Path
with open('samples.tsv') as f:
    design=list(csv.DictReader(f,delimiter='\t'))
for id0 in sorted({a['id'] for a in design}):
    i=int(id0[3:])
    rows=[a for a in design if a['id']==id0]
    m=collections.defaultdict(list)
    with gzip.open(Path('local/raw')/(id0+'.gz'),'rt',errors='replace') as f:
        for r in csv.reader(f,delimiter='\t'):
            if r and r[0]=='!series_matrix_table_begin':break
            if r and r[0].startswith('!Sample_'):m[r[0][8:]].append(r[1:])
    samples=m['geo_accession'][0]
    assert set(samples)=={a['gsm'] for a in rows} and len(samples)==len(rows)
    assert set(m['platform_id'][0])=={'GPL570'}
    ch=m['characteristics_ch1']
    result={}
    for j,g in enumerate(samples):
        t=m['title'][0][j]
        s=m['source_name_ch1'][0][j]
        c='|'.join(v[j] for v in ch)
        donor=t
        arm=''
        if i==3467:
            donor=re.search(r'(\d+)T?$',t)[1]
            arm='C' if 'unaffected' in t else 'D'
        if i==3678:
            donor=t.split('_')[-1]
            arm='C' if '_normal_' in t else 'D'
        if i==33630 and re.fullmatch(r'\d+[NT]',t):
            donor=t[:-1]
            arm='C' if t.endswith('N') else 'D'
            assert ('papillary' in c)==(arm=='D')
        if i==60542:
            donor=re.match(r'\d+',t)[0]
            arm='D' if re.match(r'^\d+-PT-N[01],Papillary thyroid carcinoma,',t) else 'C' if re.match(r'^\d+-N,Normal thyroid,',t) else ''
        if i==38713:arm='D' if 'active disease (involved mucosa)' in s else 'C' if 'non-inflammatory control' in s else ''
        if i==16879:arm='D' if 'disease: UC' in c and 'Before first' in c else 'C' if 'disease: Control' in c and 'tissue: Colon' in c else ''
        if i==13367 and 'biopsy;' in t:
            donor=t.split(',')[0]
            arm={'UC inflamed':'D','Control':'C'}.get(c,'')
        if i==9452:
            donor=t.split('_')[-1]
            arm='C' if ch[0][j].startswith('Control subject') else 'D' if 'macroscopic inflammation vissible' in ch[0][j] else ''
        result[g]=(donor,arm)
    counts=collections.Counter(result.values())
    for a in rows:
        donor,arm=result[a['gsm']]
        ok=bool(arm) and (a['task']=='UC' or all(counts[donor,z]==1 for z in 'CD'))
        assert int(ok)==int(a['use'])
        if ok:
            assert (donor,arm)==(a['donor'],a['arm']) and counts[donor,arm]==1
            if i==60542:
                pair=[j for j,g in enumerate(samples) if result[g][0]==donor and result[g][1]]
                assert len(pair)==2 and all(x[pair[0]]==x[pair[1]] for x in ch[1:3])
    print(id0,len(rows),sum(int(r['use']) for r in rows))
