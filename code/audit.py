import csv,collections
def read(p):
 with open(p+'.tsv') as f:yield from csv.DictReader(f,delimiter='\t')
ys={(r['task'],r['target'],r['gene']):float(r['y']) for r in read('observed')}
ps=collections.defaultdict(dict)
for r in read('pred'):
 ps[r['task'],r['dev'],r['method']][r['gene']]=(float(r['e']),float(r['h']))
assert len(ps)==64 and len(ys)==8000 and all(len(x)==1000 for x in ps.values())
rr=list(read('results'))
assert len({(r['task'],r['dev'],r['target'],r['method']) for r in rr})==len(rr)==256
for r in rr:
 t,k,l,m=[r[i] for i in ['task','dev','target','method']]
 z=[(e,h,ys[t,l,g]) for g,(e,h) in ps[t,k,m].items()]
 proj=sum(e*y for e,h,y in z)/sum(e*e for e,h,y in z)
 v=dict(projection=proj,gap=abs(1-proj),score=sum(2*h+40*max(y-e-h,e-y-h,0) for e,h,y in z)/1000,coverage=sum(e-h<=y<=e+h for e,h,y in z)/1000,width=sum(2*h for e,h,y in z)/1000,mae=sum(abs(e-y) for e,h,y in z)/1000,direction=sum(e*y>0 for e,h,y in z)/1000)
 for i,x in v.items():assert abs(float(r[i])-x)<1e-8,(t,k,l,m,i,x)
print('PASS 256 comparisons x 7 statistics independently calculated from predictions and target means')
