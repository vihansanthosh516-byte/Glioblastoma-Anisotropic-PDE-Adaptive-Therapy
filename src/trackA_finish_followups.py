"""Supplemental evidence for previously rate-limited indexes and ambiguous search windows."""
import datetime as dt
import hashlib
from pathlib import Path
import json
import time
import requests
from trackA_finish_search import END,run
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'output'
def main():
    first=json.loads((OUT/'trackA_finish_search.json').read_text('utf8'))['records']
    report={'utc':dt.datetime.now(dt.timezone.utc).isoformat(),'retry':[],'github':[]}
    for x in first:
        if 'total' in x:continue
        report['retry'].append(run(x['database'],x['query']))
        if x['database']=='arXiv':time.sleep(4)
    x,=[r for r in first if r['database']=='GitHub' and r['total']>100]
    params=dict(x['params'],per_page=80,sort='stars',order='desc')
    urls=set()
    for page in range(1,14):
        entry={'url':END['GitHub'],'params':dict(params,page=page)}
        report['github'].append(entry)
        try:
            response=requests.get(entry['url'],params=entry['params'],timeout=30)
            entry.update(status=response.status_code,sha256=hashlib.sha256(response.content).hexdigest())
            response.raise_for_status()
            data=response.json()
            got=[x['html_url'] for x in data['items']]
            urls.update(got)
            entry.update(hits=got,total=data['total_count'],incomplete=data['incomplete_results'],returned=len(got))
            if len(got)==0 or page*params['per_page']>=entry['total']:break
        except requests.RequestException as e:
            entry.update(error=str(e)[:180])
            break
        time.sleep(7)
    src=json.loads((OUT/'trackA_finish_screen.json').read_text('utf8'))
    z=next(iter(src['GitHub'].values()))
    initial=set(x['hits']+z['additional_hits'])
    report['github_overlap']={'first_distinct':len(initial),'repeat_distinct':len(urls),'combined':len(initial|urls),
                              'new_repos':sorted(urls-initial),'not_repeated':sorted(initial-urls)}
    report['probes']=[
        {'service':'PubMed','q':'CNAPE','total':1,'returned':1},
        {'service':'EuropePMC','q':'CNAPE','total':8,'returned':1,'note':'First connectivity probe timed out. Subsequent page returned one record.'},
        {'service':'GitHub','q':'CNAPE','total':4,'returned':4},
        {'service':'SemanticScholar','q':'CNAPE','total':11,'returned':11},
        {'service':'GoogleScholar','q':'CDKN2A glioblastoma prediction transcriptomics','status':429,'total':None},
        {'service':'OpenAlex','q':'CNAPE','returned':1,'note':'Initial one-result probe. Full query and totals captured by the main search.'},
    ]
    # Probe counts above are transcription of connectivity checks, not extra studies.
    print(report['github_overlap'])
    (OUT/'trackA_finish_followups.json').write_text(json.dumps(report,indent=1,ensure_ascii=False)+'\n','utf8')
if __name__=='__main__':main()
