"""Literature and software inventory. No patient data. Run with --resume to retry failed sources."""
from pathlib import Path
import argparse
import concurrent.futures as futures
import datetime as dt
import json
import hashlib
import time
import xml.etree.ElementTree as ET
import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'output' / 'trackA_finish_search.json'
PUB = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
END = {
    'PubMed': PUB+'esearch.fcgi',
    'EuropePMC': 'https://www.ebi.ac.uk/europepmc/webservices/rest/search',
    'OpenAlex': 'https://api.openalex.org/works',
    'SemanticScholar': 'https://api.semanticscholar.org/graph/v1/paper/search/bulk',
    'GitHub': 'https://api.github.com/search/repositories',
    'arXiv': 'https://export.arxiv.org/api/query',
    'GoogleScholar': 'https://scholar.google.com/scholar',
}
# Focused questions plus a deliberately broader methods and deployment screen.
Q = {
    'PubMed': [
        'CNAPE', 'RCANE AND cancer',
        '(CDKN2A OR p16INK4A OR 9p21 OR MTAP) AND (glioma OR glioblastoma) AND ("homozygous deletion" OR "deep deletion" OR "zero cop*" OR "biallelic loss") AND (RNA OR transcriptom* OR mRNA OR expression) AND (predict* OR detect* OR infer* OR impute* OR surrogate*)',
        '(CDKN2A[tiab] OR 9p21[tiab]) AND ("homozygous deletion"[tiab] OR "deep deletion"[tiab]) AND (transcriptom*[tiab] OR "RNA-seq"[tiab] OR "gene expression"[tiab]) AND (infer*[tiab] OR classif*[tiab] OR detect*[tiab] OR predict*[tiab])',
        '("copy number alteration*"[Title] OR "copy number aberration*"[Title] OR "copy number variation*"[Title] OR "copy number chang*"[Title] OR "copy number inference"[Title] OR "chromosomal imbalance*"[Title]) AND (RNA-seq[Title] OR transcriptom*[Title] OR "gene expression"[Title] OR "RNA sequencing"[Title])',
        '("bulk RNA"[tiab] OR "bulk RNA-seq"[tiab] OR "bulk transcriptom*"[tiab]) AND ("copy number"[tiab] OR CNA[tiab]) AND (inference[tiab] OR infer*[tiab] OR predict*[tiab] OR segment*[tiab]) AND cancer',
        '("copy number"[tiab] OR "homozygous deletion"[tiab]) AND ("single sample"[tiab] OR "single specimen"[tiab] OR "reference free"[tiab] OR "within sample"[tiab]) AND (RNA-seq[tiab] OR transcriptom*[tiab] OR "gene expression"[tiab])',
        '("CDKN2A"[tiab] OR "MTAP"[tiab]) AND (glioblastoma[tiab] OR glioma[tiab]) AND (triage[tiab] OR "confirmatory testing"[tiab] OR "testing algorithm"[tiab] OR "reflex testing"[tiab] OR "screening strategy"[tiab])',
        '(glioblastoma[tiab] OR glioma[tiab]) AND ("tissue availability"[tiab] OR "insufficient tissue"[tiab] OR "limited tissue"[tiab] OR "remaining tissue"[tiab] OR "tissue exhaustion"[tiab]) AND (sequencing[tiab] OR molecular[tiab] OR testing[tiab])',
        '("verification bias"[tiab] OR "two phase sampling"[tiab] OR "two-phase design"[tiab] OR "selective verification"[tiab]) AND (biomarker*[tiab] OR "diagnostic accuracy"[tiab] OR "risk prediction"[tiab])',
        '("active testing"[tiab] OR "active search"[tiab] OR "targeted sampling"[tiab] OR "budget constrained"[tiab] OR "budgeted"[tiab]) AND ("case finding"[tiab] OR screening[tiab] OR "diagnostic test*"[tiab] OR "prevalence estimation"[tiab])',
        '(glioblastoma[tiab] OR "diffuse glioma"[tiab]) AND ("whole genome sequencing"[tiab] OR "whole-genome sequencing"[tiab] OR "allele-specific copy number"[tiab] OR "absolute copy number"[tiab]) AND (RNA-seq[tiab] OR transcriptom*[tiab] OR "RNA sequencing"[tiab])',
    ],
    'EuropePMC': [
        'CNAPE', 'TITLE_ABS:(CDKN2A AND ("deep deletion" OR "homozygous deletion" OR "zero copy") AND (RNA-seq OR transcriptomic OR "gene expression") AND (prediction OR predicts OR infer OR inference OR surrogate))',
        'SRC:PPR AND (TITLE_ABS:("copy number" AND ("RNA-seq" OR "gene expression" OR transcriptomics) AND (infer* OR predict* OR detect*)) AND (TITLE_ABS:bulk OR TITLE_ABS:glioma OR TITLE_ABS:glioblastoma))',
        'SRC:PPR AND TITLE_ABS:((CDKN2A OR MTAP) AND (glioma OR glioblastoma) AND (prediction OR inference OR classification OR homozygous))',
        '("CNAPE" OR "RCANE") AND ("CDKN2A" OR "glioblastoma" OR "glioma")',
        'TITLE_ABS:("copy number" AND ("low purity" OR "tumor purity") AND ("gene expression" OR transcriptome OR RNA-seq) AND (infer* OR predict*))',
        'TITLE_ABS:((glioma OR glioblastoma) AND ("absolute copy number" OR "whole genome sequencing") AND ("RNA-seq" OR transcriptom*))',
    ],
    'OpenAlex': ['CNAPE', '"CDKN2A" "homozygous deletion" "glioblastoma" "RNA-seq" "prediction"', '"copy number" "bulk RNA-seq" "inference" "CNAPE"','"CDKN2A" "triage" "glioma" "confirmatory testing"'],
    'SemanticScholar': ['CNAPE','"CDKN2A" + (glioblastoma | glioma) + ("RNA-seq" | "gene expression") + ("homozygous deletion" | "deep deletion")','("copy number" | CNA) + ("bulk RNA" | "gene expression") + (infer* | predict*) + (cancer | tumor)'],
    'GitHub': ['CNAPE','RCANE RNA','"copy number" "RNA-seq" bulk in:readme,description','CDKN2A glioma deletion in:readme','"homozygous deletion" transcriptomics prediction in:readme','"copy number" "gene expression" prediction in:description'],
    'arXiv': ['all:"CDKN2A" AND (all:"RNA" OR all:"glioma")','(ti:"copy number" OR ti:"copy-number") AND (all:"RNA-seq" OR all:"gene expression" OR all:"transcriptomics")'],
    'GoogleScholar': ['CDKN2A glioblastoma prediction transcriptomics'],
}

def run(db, query):
    params = {
        'PubMed':dict(db='pubmed',term=query,retmode='json',retmax=10000),
        'EuropePMC':dict(query=query,format='json',pageSize=1000),
        'OpenAlex':dict(search=query,per_page=100,select='id,doi,title'),
        'SemanticScholar':dict(query=query,fields='title,externalIds'),
        'GitHub':dict(q=query,per_page=100),
        'arXiv':dict(search_query=query,start=0,max_results=100),
        'GoogleScholar':dict(q=query),
    }[db]
    record = dict(database=db, query=query, params=params, api=END[db], attempts=[])
    for attempt in range(2):
        audit = dict(utc=dt.datetime.now(dt.timezone.utc).isoformat())
        record['attempts'].append(audit)
        try:
            r=requests.get(END[db],params=params,timeout=(10,45))
            audit.update(status=r.status_code, sha256=hashlib.sha256(r.content).hexdigest())
            r.raise_for_status()
            if db=='arXiv':
                root=ET.fromstring(r.content)
                count=int(root.findtext('{*}totalResults'))
                hits=[(x.findtext('{*}id'),x.findtext('{*}title')) for x in root.findall('{*}entry')]
            elif db=='GoogleScholar':
                raise ValueError('HTML total unverified. Use manual interface.')
            elif db=='PubMed':
                d=r.json()['esearchresult']
                if 'ERROR' in d:raise ValueError(d['ERROR'])
                count=int(d['count'])
                hits=d['idlist']
                record['querytranslation']=d.get('querytranslation')
                record['warnings']=d.get('warninglist',{})
                record['errors']=d.get('errorlist',{})
            elif db=='EuropePMC':
                d=r.json()
                count=d['hitCount']
                hits=[(x['source']+':'+x['id'],x.get('doi'),x.get('title')) for x in d['resultList']['result']]
            elif db=='OpenAlex':
                d=r.json()
                count=d['meta']['count']
                hits=[(x['id'],x.get('doi'),x['title']) for x in d['results']]
            elif db=='SemanticScholar':
                d=r.json()
                count=d['total']
                hits=[(x['paperId'],(x.get('externalIds') or {}).get('DOI'),x['title']) for x in d['data']]
            elif db=='GitHub':
                d=r.json()
                count=d['total_count']
                hits=[x['html_url'] for x in d['items']]
                record['incomplete_results']=d['incomplete_results']
            record.update(total=count,returned=len(hits),hits=hits)
            break
        except Exception as exc:
            audit['error']=type(exc).__name__+' '+str(exc)[:140]
            if db=='GoogleScholar' or audit.get('status') in (400,401,403,429):break
            if not attempt:time.sleep(3)
    print(db, query[:34], record.get('total','unavailable'), flush=True)
    return record

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--resume',action='store_true')
    args=ap.parse_args()
    previous={}
    if OUT.exists() and args.resume:
        previous={(x['database'],x['query']):x for x in json.loads(OUT.read_text('utf8'))['records']}
    def part(db):
        results=[]
        for q in Q[db]:
            item=previous.get((db,q))
            if item is None or ('total' not in item and db!='GoogleScholar'):
                new=run(db,q)
                if item:new['attempts']=item['attempts']+new['attempts']
                item=new
                time.sleep({'GitHub':6.5,'arXiv':3.2,'PubMed':0.6}.get(db,1.2))
            results.append(item)
        return results
    with futures.ThreadPoolExecutor(max_workers=len(Q)) as pool:
        records=sum(pool.map(part,Q),[])
    assert len(records)==sum(map(len,Q.values()))
    OUT.write_text(json.dumps(dict(
        description='Index totals at request time. First page per search except PubMed IDs (cap 10000). No total indicates unavailable, never zero. Semantic Scholar totals approximate. Queries overlap. Metadata only.',
        records=records),ensure_ascii=False,indent=1)+'\n','utf8')
if __name__=='__main__':main()
