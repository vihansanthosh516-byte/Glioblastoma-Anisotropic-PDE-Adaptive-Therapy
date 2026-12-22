import requests,json
def query(filters,**kw):
    obj=dict(filters=json.dumps(dict(op='and',content=[dict(op='in',content=dict(field=k,value=v)) for k,v in filters.items()])),**kw)
    r=requests.get('https://api.gdc.cancer.gov/files',params=obj,timeout=45)
    r.raise_for_status()
    return r.json()['data']
from pathlib import Path
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[1]
manifest = json.loads((ROOT/'output/trackA_a23_manifest.json').read_text())
prior = {x[a]['uuid'] for c in manifest['cohorts'].values() for x in c['files'] for a in ('dna','rna')}
groups = defaultdict(lambda: defaultdict(set))
queries = []
for assay, (kind, workflow) in manifest['assays'].items():
    filters = {'access':['open'], 'cases.primary_site':['Brain'],
               'analysis.workflow_type':[workflow], 'data_type':[kind]}
    data = query(filters, size=10000, fields='cases.case_id,cases.project.project_id,file_size')
    assert data['pagination']['total'] == len(data['hits'])
    queries.append(dict(filters=filters, files=len(data['hits'])))
    for hit in data['hits']:
        for case in hit['cases']:
            g = groups[case['project']['project_id']]
            g[assay].add(case['case_id'])
            if hit['id'] in prior:
                g['prior'].add(case['case_id'])
for assay, (kind, workflow) in manifest['assays'].items():
    filters = dict(queries[list(manifest['assays']).index(assay)]['filters'])
    filters['cases.project.project_id'] = [p for p,g in groups.items() if g['dna'] and not p.startswith('TCGA')]
    fields = ('cases.case_id,cases.project.project_id,cases.samples.sample_id,cases.samples.sample_type,'
              'cases.samples.portions.analytes.aliquots.aliquot_id,associated_entities.entity_id')
    data = query(filters, size=3000, fields=fields)
    assert data['pagination']['total'] == len(data['hits'])
    for hit in data['hits']:
        ids = {e['entity_id'] for e in hit['associated_entities']}
        for case in hit['cases']:
            g = groups[case['project']['project_id']]
            seen = set()
            for s in case['samples']:
                linked = ids & ({s['sample_id']} | {q['aliquot_id'] for p in s.get('portions',[])
                    for a in p.get('analytes',[]) for q in a.get('aliquots',[])})
                seen.update(linked)
                if linked and s['sample_type']=='Primary Tumor':
                    g[assay+'_primary'].add((case['case_id'],s['sample_id']))
            if ids-seen or not ids:
                g['unresolved'].add(case['case_id'])
results = {}
for project,g in sorted(groups.items()):
    if not g['dna']:
        continue
    pairs = g['dna'] & g['rna']
    results[project] = dict(dna=len(g['dna']), paired=len(pairs),
        prior_paired=len(pairs & g['prior']), unmatched_to_manifest=len(pairs-g['prior']),
        reserved=project.startswith('TCGA'))
    if not project.startswith('TCGA'):
        shared = {c for c,s in g['dna_primary'] & g['rna_primary']}
        results[project].update(primary_shared=len(shared), remaining_primary=len(shared-g['prior']),
            unresolved_remaining=len((pairs-g['prior']) & g['unresolved']))
assert sum(x['prior_paired'] for x in results.values()) > 0
report = dict(source=manifest['source'],queries=queries,projects=results,
    ceiling=sum(x['remaining_primary']+x['unresolved_remaining'] for x in results.values() if not x['reserved']),
    historical_minimum=50, per_class=15,
    rule='paper/trackA_a23_prereg_R_2026-12-12.md',
    limits='Brain site, case-level only. Includes other diagnoses, normal tissue and models. UUID overlap may miss replacements. No outcome values.')
out = ROOT/'output/trackA_gdc_refresh_2026-12-22.json'
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.loads(out.read_text())['projects'])
