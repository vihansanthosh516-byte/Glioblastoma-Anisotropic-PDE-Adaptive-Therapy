"""Count metadata and assay profiles only. Never request expression or copy-number values."""
from collections import Counter, defaultdict
import concurrent.futures as futures
import requests
import json
import datetime as dt
import hashlib
from pathlib import Path
import re
import time

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'output' / 'trackA_finish_inventory.json'
GDC = 'https://api.gdc.cancer.gov/'
CBIO = 'https://www.cbioportal.org/api/'
AUDIT = []
def get(url,params=None,post=False):
    for attempt in range(3):
        item={'url':url, 'params': params,'method':'POST' if post else 'GET'}
        AUDIT.append(item)
        try:
            r=(requests.post(url,json=params,timeout=55) if post else requests.get(url,params=params,timeout=55))
            item.update(status=r.status_code,sha256=hashlib.sha256(r.content).hexdigest())
            r.raise_for_status()
            data=r.json()
            if isinstance(data,list):item['returned']=len(data)
            elif 'data' in data:
                item['returned']=len(data['data']['hits'])
                item['total']=data['data']['pagination']['total']
                assert item['returned']==item['total']
            return data
        except Exception as exc:
            item['error']=str(exc)[:180]
            if attempt==2:raise
            time.sleep(2+attempt)

def filt(p):
    return {'op':'and','content':[{'op':'in','content':{'field':k,'value':v}} for k,v in p.items()]}
def gdc():
    version=get(GDC+'status')
    projects=get(GDC+'projects',{'size':1000,'fields':'project_id,name,primary_site'})['data']['hits']
    ids=sorted(p['project_id'] for p in projects if not p['project_id'].startswith(('TCGA','CPTAC')))
    conditions={'cases.project.project_id':ids,'cases.primary_site':['Brain','Other and unspecified parts of central nervous system','Meninges','Other and ill-defined sites'],
                'access':['open'],'data_type':['Gene Level Copy Number','Allele-specific Copy Number Segment','Copy Number Segment','Gene Expression Quantification']}
    fields=['data_type','analysis.workflow_type','associated_entities.entity_submitter_id','associated_entities.entity_type',
            'cases.project.project_id','cases.submitter_id','cases.diagnoses.primary_diagnosis','cases.diagnoses.morphology',
            'cases.samples.submitter_id','cases.samples.sample_type','cases.samples.portions.analytes.aliquots.submitter_id']
    payload={'filters':filt(conditions),'fields':','.join(fields),'size':10000}
    items=get(GDC+'files',payload,True)['data']['hits']
    totals=Counter()
    matched=defaultdict(set)
    histology=Counter()
    for x in items:
        assay=x['data_type']+' / '+x.get('analysis',{}).get('workflow_type','?')
        ids={a['entity_submitter_id'] for a in x.get('associated_entities',[]) if a.get('entity_type')=='aliquot'}
        for c in x.get('cases',[]):
            project=c['project']['project_id']
            typed=any('glioblastoma' in d.get('primary_diagnosis','').lower() or d.get('morphology','').startswith(('9440','9441','9442','9445')) for d in c.get('diagnoses',[]))
            for s in c.get('samples',[]):
                if not ids.intersection(a['submitter_id'] for p in s.get('portions',[]) for an in p.get('analytes',[]) for a in an.get('aliquots',[])):continue
                if s.get('sample_type')!='Primary Tumor':continue
                totals[project+' / '+assay]+=1
                if typed:
                    histology[project+' / '+assay]+=1
                    matched[(project,c['submitter_id'],s['submitter_id'])].add(assay)
    pairs=Counter()
    for (project,case,specimen),assays in matched.items():
        if any(a.startswith('Gene Expression') for a in assays):
            for a in assays:
                if 'Copy Number' in a:pairs[project+' / '+a]+=1
    return dict(data_release=version['data_release'],all_projects=len(projects),files=len(items),
                primary_file_links=totals,gbm_primary_file_links=histology,gbm_same_sample_pairs=pairs,
                caution='Discovery of candidate primary specimen links only. Diagnosis terms and morphology may miss miscoded cases. IDH, treatment, assay quality, unique aliquot and model provenance unverified. Multiple workflows may cover one specimen.')

def cbio():
    studies=get(CBIO+'studies')
    include='glioma|glioblastoma|brain tumo|pan-cancer|pan cancer|solid tumors|solid cancers|central nervous system|gbm|difg'
    exclude='tcga|cptac|paraganglioma|pheochromocytoma|neuroblastoma|pediatric|child'
    cohort=[s for s in studies if re.search(include,s['name']+' '+s['studyId'],re.I) and not re.search(exclude,s['name']+' '+s['studyId'],re.I)]
    def study(s):
        spec=dict(id=s['studyId'],title=s['name'],n_all=s.get('allSampleCount'))
        try:
            p=get(CBIO+'studies/'+s['studyId']+'/molecular-profiles')
            spec['assays']=[(r['molecularProfileId'],r['molecularAlterationType'],r['datatype']) for r in p]
            spec['rna_and_cna_profiles']=all(any(k==a[1] for a in spec['assays']) for k in ('MRNA_EXPRESSION','COPY_NUMBER_ALTERATION'))
        except Exception as e:spec['failure']=str(e)[:180]
        return spec
    with futures.ThreadPoolExecutor(max_workers=3) as pool:details=list(pool.map(study,cohort))
    return dict(listed=len(studies),include=include,exclude=exclude,profiles=details,
                caution='Study-level profiles only. A study can combine sources, include TCGA cases or use disjoint assays. Discrete CNA is not a whole-gene integer endpoint.')
def main():
    report={'utc':dt.datetime.now(dt.timezone.utc).isoformat(),'queries':AUDIT}
    for name,task in [('gdc',gdc),('cbio',cbio)]:
        try:report[name]=task()
        except Exception as exc: report[name]={'failed':repr(exc)}
        print(name,str(report[name])[:1500],flush=True)
        OUT.write_text(json.dumps(report,indent=1,ensure_ascii=False)+'\n','utf8')
if __name__=='__main__':main()
