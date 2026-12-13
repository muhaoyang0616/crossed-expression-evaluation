import json,urllib.parse,subprocess,pathlib
f={'op':'and','content':[{'op':'=','content':{'field':k,'value':v}} for k,v in [('cases.project.project_id','TCGA-THCA'),('analysis.workflow_type','STAR - Counts'),('data_type','Gene Expression Quantification'),('access','open')]]}
url='https://api.gdc.cancer.gov/files?'+urllib.parse.urlencode(dict(filters=json.dumps(f,separators=(',',':')),fields='file_name,md5sum,file_size,cases.submitter_id,cases.samples.submitter_id,cases.diagnoses.primary_diagnosis,cases.diagnoses.is_primary_disease,cases.diagnoses.tissue_or_organ_of_origin,cases.samples.sample_type',size=2000),quote_via=urllib.parse.quote)
p=pathlib.Path('local/meta.json');p.parent.mkdir(exist_ok=True)
if not p.exists():subprocess.run(['curl','-fsSL','--max-time','90',url,'-o',str(p)],check=True)
import collections,csv
data=json.loads(p.read_text())['data']
assert data['pagination']['total']==len(data['hits'])
samples=collections.defaultdict(dict)
for hit in data['hits']:
 case,=hit['cases'];sample,=case['samples'];patient=case['submitter_id']
 hist={x['primary_diagnosis'] for x in case['diagnoses'] if x.get('tissue_or_organ_of_origin')=='Thyroid gland'}
 if len(hist)!=1 or not next(iter(hist)).startswith('Papillary '):continue
 role={'Primary Tumor':'01','Solid Tissue Normal':'11'}.get(sample['sample_type'])
 if role is None:continue
 assert sample['submitter_id'].startswith(patient+'-'+role)
 assert role not in samples[patient]
 samples[patient][role]=(patient,role,hit['id'],hit['md5sum'],hit['file_size'])
rows=[arms[role] for patient,arms in sorted(samples.items()) if len(arms)==2 for role in ['01','11']]
assert len(rows)==118 and len({r[3] for r in rows})==118
print(len(rows),sum(r[4] for r in rows),len(data['hits']))
with open('local/candidates.tsv','w') as h:
 w=csv.writer(h,delimiter='\t',lineterminator='\n');w.writerow('patient role uuid md5 size'.split());w.writerows(rows)
