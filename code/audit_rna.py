"""Recalculate the RNA-seq scores and sharp rectangular bounds from aggregate inputs."""
from collections import defaultdict
import csv
from math import isclose, fsum
def read(name):
    with open(name+'.tsv') as stream:
        return list(csv.DictReader(stream,delimiter='\t'))
def check(row,field,v):
    if not isclose(float(row[field]),v,abs_tol=1e-8,rel_tol=1e-9):
        raise ValueError((row,field,v))
def loss(a,y):
    lo,hi=a
    return hi-lo+40*(max(lo-y,0)+max(y-hi,0))
obs=defaultdict(dict)
for r in read('rna_observed'):
    key=r['study']
    assert r['gene'] not in obs[key]
    obs[key][r['gene']]=r
scores=read('rna_scores')
bounds=read('rna_bounds')
assert len(scores)==288 and len(bounds)==48 and len(obs)==3
for key,data in obs.items():
    f={}
    for r in read(key+'_forecast'):
        e,h=float(r['e']),float(r['h'])
        k=r['method'],r['dev'],r['gene']
        assert k not in f and h>0 and r['study']==key
        f[k]=(e-h,e+h)
    assert len(f)==16000
    def genes(r):
        return sorted(g for g,x in data.items() if r['panel']=='all' or x['passed']=='TRUE')
    for r in scores:
        if r['study']!=key:continue
        g=genes(r)
        check(r,'n',len(g))
        check(r,'score',fsum(loss(f[r['rule'],r['dev'],i],float(data[i][r['target']])) for i in g)/len(g))
    for r in bounds:
        if r['study']!=key:continue
        minima=[]; maxima=[]
        for i in genes(r):
            a,b=(f[r['rule'],k,i] for k in 'OR')
            lo,hi=sorted(float(data[i][k]) for k in 'LT')
            values=[loss(b,y)-loss(a,y) for y in (*a,*b,lo,hi) if lo<=y<=hi]
            minima.append(min(values));maxima.append(max(values))
        check(r,'boxMin',fsum(minima)/len(minima))
        check(r,'boxMax',fsum(maxima)/len(maxima))
print('RNA-seq audit passed: 288 mean scores, 48 pairs of box extrema')
