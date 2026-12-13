"""Recover PubMed titles and screen metadata from full page walks and forward citations.

No patient files or full-text downloads. Save identifiers, titles, matched terms and query counts.
"""
import concurrent.futures as futures
from collections import defaultdict, Counter
import datetime as dt
from pathlib import Path
import time
import json
import re
import hashlib
import requests
import xml.etree.ElementTree as ET
from trackA_finish_search import OUT, PUB, END

HERE=Path(__file__).resolve().parents[1]/'output'
FILE=HERE/'trackA_finish_screen.json'
CITES=['31581092','40993228','15339302','34031906']
checks={
    'locus and RNA or prioritization': [r'CDKN2[AB]|9p21|MTAP|INK4[ab]',r'transcriptom|RNA|expression|triag|detect|surrogate|screen|predict|prioriti[sz]'],
    'RNA to DNA': [r'copy.?number|chromosom\w* imbalance|homozygous deletion|\bCNA[s]?\b',r'RNA|transcriptom|gene expression',r'infer|predict|estimat|detect|method|assess|classif|algorithm|imput|profil|reconstruct'],
    'glioma and paired data':[r'glioblastoma|\bglioma',r'whole.genome|whole.exome|WES|WGS|copy.number',r'RNA|transcriptom|expression'],
    'verification sampling':[r'two.phase|active search|active testing|risk.based sampling|verification bias|stratified sampling|budget',r'prevalence|case detect|case find|burden|yield|recall|sensitivity|assay|verif|diagnostic accuracy'],
    'citation of RNA tools':[r'\bCNAPE\b|\bRCANE\b'],
}
def tags(s):
    return [k for k,v in checks.items() if all(re.search(a,s,re.I) for a in v)]
audit=[]
def fetch(url,params):
    for a in range(3):
        op=dict(url=url,params=params,utc=dt.datetime.now(dt.timezone.utc).isoformat())
        audit.append(op)
        try:
            r=requests.get(url,params=params,timeout=(15,65))
            op.update(status=r.status_code,sha256=hashlib.sha256(r.content).hexdigest())
            r.raise_for_status()
            return r,op
        except Exception as exc:
            op['error']=str(exc)[:180]
            if op.get('status') in (400,403,429) or a==2:break
            time.sleep(4+3*a)
    return None,op
def pubmed(records):
    ids=sorted(set(i for row in records if row['database']=='PubMed' for i in row['hits']))
    found={}
    for start in range(0,len(ids),100):
        r,q=fetch(PUB+'efetch.fcgi',dict(db='pubmed',id=','.join(ids[start:start+100]),retmode='xml'))
        if r is None:continue
        root=ET.fromstring(r.content)
        articles=root.findall('.//MedlineCitation')+root.findall('.//BookDocument')
        q['returned']=len(articles)
        for article in articles:
            pmid=article.findtext('PMID')
            node=article.find('Article/ArticleTitle')
            if node is None:node=article.find('Book/BookTitle')
            title=''.join(node.itertext())
            abstract=' '.join(''.join(s.itertext()) for s in article.findall('.//Abstract/AbstractText'))
            found[pmid]=dict(title=title,has_abstract=bool(abstract),flags=tags(title+' '+abstract),title_flags=tags(title))
        time.sleep(0.65)
    print('PubMed',len(ids),len(found),flush=True)
    return dict(requested=len(ids),missing=sorted(set(ids)-found.keys()),articles=found)
def pages(db,records):
    extra={}
    for i,record in enumerate(records):
        if record['database']!=db or record.get('total',0)<=record.get('returned',0):continue
        params=record['params'].copy()
        page=1
        hits=[]
        if db=='SemanticScholar':
            # Cursor is opaque. Re-obtain the first page and check for drift.
            r,op=fetch(END[db],params.copy())
            if r is None:continue
            d=r.json()
            op.update(total=d['total'],returned=len(d['data']))
            if [x['paperId'] for x in d['data']]!=[x[0] for x in record['hits']]:
                extra[str(i)]={'error':'first page changed'}
                continue
            if not d.get('token'):continue
            params['token']=d['token']
            time.sleep(1.4)
        while page<12:
            page+=1
            if db!='SemanticScholar':params['page']=page
            r,op=fetch(END[db],params.copy())
            if r is None:break
            d=r.json()
            if db=='GitHub':
                h=[x['html_url'] for x in d['items']]
                op.update(total=d['total_count'],returned=len(h),incomplete_results=d['incomplete_results'])
            if db=='OpenAlex':
                h=[(x['id'],x.get('doi'),x.get('title')) for x in d['results']]
                op.update(total=d['meta']['count'],returned=len(h))
            if db=='SemanticScholar':
                h=[(x['paperId'],(x.get('externalIds') or {}).get('DOI'),x['title']) for x in d['data']]
                op.update(total=d['total'],returned=len(h))
            hits+=h
            if not h:break
            if db=='SemanticScholar':
                if not d.get('token'):break
                params['token']=d['token']
            elif len(hits)+record['returned']>=op['total']:break
            time.sleep(7 if db=='GitHub' else 1.5)
        keys=[x if db=='GitHub' else x[0] for x in record['hits']+hits]
        extra[str(i)]={'query':record['query'],'first_reported_total':record['total'],'distinct_retrieved':len(set(keys)),'additional_hits':hits}
        print(db,i,len(set(keys)),flush=True)
        time.sleep(1.5)
    return extra
def citations():
    cites={}
    for pmid in CITES:
        url='https://www.ebi.ac.uk/europepmc/webservices/rest/MED/'+pmid+'/citations'
        r,q=fetch(url,dict(format='json',pageSize=1000))
        if r is None:continue
        d=json.loads(r.content.decode('utf8'))
        h=[(x.get('source'),x.get('id'),x.get('title')) for x in d.get('citationList',{}).get('citation',[])]
        q.update(total=d.get('hitCount'),returned=len(h))
        cites[pmid]=h
        time.sleep(1.2)
    return cites
def main():
    records=json.loads(OUT.read_text('utf8'))['records']
    result={'source_sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),'audit':audit,'patterns':checks}
    with futures.ThreadPoolExecutor(5) as pool:
        jobs={'pubmed':pool.submit(pubmed,records),'citations':pool.submit(citations)}
        for db in ['SemanticScholar','GitHub','OpenAlex']:jobs[db]=pool.submit(pages,db,records)
        for key,f in jobs.items():
            try:result[key]=f.result()
            except Exception as exc:result[key]={'error':repr(exc)}
    flagged=defaultdict(list)
    for i,r in enumerate(records):
        if r['database'] not in ('SemanticScholar','OpenAlex','EuropePMC'):continue
        for key,doi,title in r.get('hits',[])+result.get(r['database'],{}).get(str(i),{}).get('additional_hits',[]):
            for flag in tags(title or ''):flagged[flag].append([key,title])
    for pmid,rows in result['citations'].items():
        if pmid=='error':continue
        for k,i,title in rows:
            for flag in tags(title or ''):flagged[flag].append([k+':'+i,title])
    result['other_title_screen']=flagged
    result['pubmed_flags']=Counter(flag for x in result['pubmed'].get('articles',{}).values() for flag in x['flags'])
    result['limitations']='Metadata and abstract regex triage can miss related work. Flags overlap. PubMed IDs deduplicated. Other title flags retain duplicates across queries. Forward citations indexed by Europe PMC only.'
    FILE.write_text(json.dumps(result,indent=1,ensure_ascii=False)+'\n','utf8')
    print(result['pubmed_flags'])
if __name__=='__main__':main()
