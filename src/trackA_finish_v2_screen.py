"""Trace the v2 bibliographic hits and public article metadata. No biospecimen data endpoints."""
from pathlib import Path
from collections import Counter
import hashlib
import json
import re
import time
from xml.etree import ElementTree as ET
import trackA_finish_screen as base

OUT=Path(__file__).resolve().parents[1]/"output"
SOURCE=OUT/"trackA_finish_v2_search.json"
PATTERNS={
    "candidate RNA + sequencing":[r'RNA.?seq|RNA sequencing|transcriptom|RNA profiling|bulk RNA',
                                  r'whole.genome|whole.exome|exome sequenc|\bWES\b|\bWGS\b|DNA sequencing',
                                  r'glioblastoma|\bGBM\b|glioma'],
    "possible primary material":[r'resect|primary tumo|biops|patient.derived|newly diagnosed|treatment.na[iï]ve|multi.regio|longitudinal|serially|matched .{0,40}tumo'],
    "non-bulk concern":[r'single.cell|single.nucle|snRNA|scRNA|organoid|xenograft|spatial'],
    "old-cohort mention":[r'\bTCGA\b|Cancer Genome Atlas|\bCPTAC\b|GLASS Consortium'],
    "possible absolute reference":[r'purity|copy number|copy.number|CNV|SCNA|GISTIC|facets|ascat|sequenza|allele.specific'],
    "partial verification":[r'selective label|verif[yi]|selective test|unobserved|partially identified|partial identification|missing labels|unverified|missing outcome|active testing',r'calibrat|model eval|diagnos|sharp|bound|verif|audit'],
    "assay allocation":[r'recalibrat|calibration slope|risk score|model updating|risk model|logistic regression',r'budget|allocat|validation sampling|two.phase|optimal design|outcome.dependent|subsampl|sampling'],
    "calibration and missing labels":[r'slope|logistic regression|calibrat',r'verification bias|partial verification|partially identif|selective label|missing outcome|unverified|active learning|active testing'],
}


def names(s):
    return [k for k,pats in PATTERNS.items() if all(re.search(p,s,re.I) for p in pats)]


def main():
    records=json.loads(SOURCE.read_text("utf8"))["records"]
    assert all(r.get("total")==r.get("returned")==len(r["hits"]) for r in records)
    new_queries=[i for i,r in enumerate(records) if r.get("warnings",{}).get('quotedphrasesnotfound')]
    num=Counter()
    publications={}
    for i,r in enumerate(records):
        db=r['database']
        num[db]+=r["returned"]
        for x in r["hits"]:
            if db=="PubMed":
                key,title="MED:"+x,None
            elif db=="GitHub":key,title=x,x
            elif db=="arXiv":key,title=x
            else:key,doi,title=x
            entry=publications.setdefault(str(key),dict(title=title,queries=[]))
            if not entry['title']:entry['title']=title
            entry['queries'].append(i)
    pm={k.split(':')[1] for k in publications if k.startswith('MED:')}
    ids=sorted(pm)
    seen=set()
    for start in range(0,len(ids),70):
        params=dict(db="pubmed",id=",".join(ids[start:start+70]),retmode="xml")
        r,item=base.fetch(base.PUB+"efetch.fcgi",params)
        if r is None:continue
        rows=ET.fromstring(r.content).findall(".//MedlineCitation")
        item["returned"]=len(rows)
        for row in rows:
            pmid=row.findtext("PMID")
            key="MED:"+pmid
            seen.add(pmid)
            rec=publications[key]
            title=''.join(row.find('Article/ArticleTitle').itertext())
            abstract=' '.join(''.join(t.itertext()) for t in row.findall('.//Abstract/AbstractText'))
            rec.update(title=title,has_abstract=bool(abstract),screen=names(title+" "+abstract))
        time.sleep(.7)
    for value in publications.values():value.setdefault('screen',names(value['title'] or ''))
    counts=Counter(k for v in publications.values() for k in v['screen'])
    candidates=[k for k,v in publications.items() if 'candidate RNA + sequencing' in v['screen'] and
        'possible primary material' in v['screen']]
    result=dict(search_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),n_queries=len(records),counts_by_engine=num,
        counts_are_full_returned_pages=True,unmatched_pubmed_phrase_query_indices=new_queries,
        pubmed_requested=len(ids),pubmed_metadata_missing=sorted(pm-seen),publication_keys=len(publications),
        pubmed_with_abstract=sum(v.get('has_abstract',False) for v in publications.values()),
        patterns=PATTERNS,flags=counts,cohort_screen=candidates,records=publications,requests=base.audit,
        scope='No patient or assay data. All index results retained. PubMed entries checked against title and available abstract. Other records title-only. Keys deduplicate within a source and across MED identifiers. Search phrases, overlaps, truncation and missing abstracts limit recall. A screen flag is not an eligibility decision.')
    path=OUT/'trackA_finish_v2_screen.json'
    path.write_text(json.dumps(result,ensure_ascii=False,indent=1)+"\n","utf8")
    x=json.loads(path.read_text("utf8"))
    print(x["counts_by_engine"],x["pubmed_requested"],x["pubmed_metadata_missing"],x["pubmed_with_abstract"],x["flags"])
    print("prioritize",len(candidates))
    print([k for k in candidates if 'old-cohort mention' not in x["records"][k]['screen']][:40])


if __name__=="__main__":main()
