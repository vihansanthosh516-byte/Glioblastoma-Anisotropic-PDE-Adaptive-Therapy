"""Cross-check stored literature, query counts, and supplemental page walks offline."""
import hashlib
import json
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]/'output'
def read(name):
    return json.loads((ROOT/('trackA_finish_'+name+'.json')).read_text('utf8'))
def collect():
    first=read('search')['records']
    screen=read('screen')
    follow=read('followups')
    assert hashlib.sha256((ROOT/'trackA_finish_search.json').read_bytes()).hexdigest()==screen['source_sha256']
    retry={(x['database'],x['query']):x for x in follow['retry']}
    counts=[]
    for i,x in enumerate(first):
        label=x['database']
        r=retry.get((label,x['query']),x)
        assert r.get('returned',0)==len(r.get('hits',[]))
        page=screen.get(label,{}).get(str(i),{}) if label in ['OpenAlex','SemanticScholar','GitHub'] else {}
        counts.append(dict(id=i,engine=label,query=x['query'],reported=r.get('total'),
                           retrieved=page.get('distinct_retrieved',r.get('returned')),
                           last_http=r['attempts'][-1].get('status')))
    ids=set(i for row in first if row['database']=='PubMed' for i in row['hits'])
    articles=screen['pubmed']['articles']
    assert set(articles)==ids and not screen['pubmed']['missing']
    by_id={}
    all_urls=[]
    for path in sorted(ROOT.glob('trackA_finish_web*.tsv')):
        lines=path.read_text('utf8').splitlines()
        for line in lines[1:]:
            code,engine,query,total,distinct,urls=line.split('\t')
            links=urls.split(' ') if urls!='-' else []
            assert len(links)==int(total) and len(set(links))==int(distinct)
            assert code not in by_id and query
            by_id[code]=dict(engine=engine,returned=int(total))
            all_urls+=links
    citations={k:len(v) for k,v in screen['citations'].items()}
    assert all(a['returned']==a['total'] for a in screen['audit'] if a['url'].endswith('/citations'))
    return dict(queries=len(counts),with_total=sum(x['reported'] is not None for x in counts),indexes=counts,
                pubmed_unique=len(ids),pubmed_abstracts=sum(x['has_abstract'] for x in articles.values()),
                pubmed_flags=screen['pubmed_flags'],citation_sources=citations,
                web_queries=len(by_id),web_engines=Counter(r['engine'] for r in by_id.values()),
                web_categories=Counter(k.split('-')[0] for k in by_id),web_results=len(all_urls),
                distinct_web_urls=len(set(all_urls)),github_repeat=follow['github_overlap'],
                limitations='Index query counts overlap. Raw web results count returned links and literature-search passages, not a corpus total. No pooling of agent query logs, which are separately documented. Titles/abstracts machine-screened. Full texts assessed selectively.')
if __name__=='__main__':
    data=collect()
    print({k:v for k,v in data.items() if k!='indexes'})
    (ROOT/'trackA_finish_evidence.json').write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n','utf8')
