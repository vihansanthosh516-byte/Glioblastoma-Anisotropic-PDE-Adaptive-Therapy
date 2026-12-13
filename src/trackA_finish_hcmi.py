"""Read GDC file metadata, separate primary human tissue from derived models and compare IDs."""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import datetime as dt
from trackA_finish_inventory import get,filt,AUDIT,GDC

OUT = Path(__file__).resolve().parents[1] / 'output'
def digest(x):
    return sha256(json.dumps(x,separators=(',',':')).encode()).hexdigest()
def assess():
    report={'utc':dt.datetime.now(dt.timezone.utc).isoformat(),'queries':AUDIT,'assay_values_read':False}
    old=json.loads((OUT/'trackA_a23_manifest.json').read_text())['cohorts']
    seen=set()
    for group in old.values():
        for x in group['files']:
            seen.update([x['case_sha256'],x['specimen_sha256'],x['rna']['uuid'],x['dna']['uuid'],x['rna']['md5'],x['dna']['md5']])
    diagnosis_fields=['age_at_diagnosis','primary_diagnosis','morphology','prior_treatment','classification_of_tumor','diagnosis_is_primary_disease']
    sample_fields=['submitter_id','specimen_type','sample_type','tissue_type','tumor_descriptor','preservation_method','portions.analytes.aliquots.submitter_id']
    fields=['file_id','md5sum','file_size','data_type','experimental_strategy','analysis.workflow_type','analysis.workflow_version',
            'associated_entities.entity_submitter_id','associated_entities.entity_type',
            'cases.submitter_id']+['cases.diagnoses.'+s for s in diagnosis_fields]+['cases.samples.'+s for s in sample_fields]
    constraints={'cases.project.project_id':['HCMI-CMDC'],'cases.primary_site':['Brain'],'access':['open'],
                 'data_type':['Gene Level Copy Number','Gene Expression Quantification'],'analysis.workflow_type':['STAR - Counts','AscatNGS']}
    report['release']=get(GDC+'status')['data_release']
    payload=dict(filters=filt(constraints),size=3000,fields=','.join(fields))
    response=get(GDC+'files',payload,True)
    assert not response.get('warnings'),response.get('warnings')
    records=response['data']['hits']
    table=defaultdict(lambda:defaultdict(dict))
    meta={}
    excluded=Counter()
    for x in records:
        workflow=x['analysis']['workflow_type']
        kind={'STAR - Counts':'rna','AscatNGS':'dna'}[workflow]
        assert (x['data_type'],x['experimental_strategy'])=={'rna':('Gene Expression Quantification','RNA-Seq'),'dna':('Gene Level Copy Number','WGS')}[kind]
        ids={a['entity_submitter_id'] for a in x['associated_entities'] if a['entity_type']=='aliquot'}
        linked=[]
        for c in x['cases']:
            for s in c.get('samples',[]):
                aliquots={a['submitter_id'] for p in s.get('portions',[]) for an in p.get('analytes',[]) for a in an.get('aliquots',[])}
                if ids & aliquots:linked.append((c,s))
        # Matched-normal WGS links two aliquots. Require one and only one
        # tumor plus an explicit same-case normal. Never match by prefix.
        if kind=='dna':
            normals=[(c,s) for c,s in linked if s.get('tissue_type')=='Normal' and s.get('sample_type')=='Blood Derived Normal']
            if len(ids)!=2 or len(linked)!=2 or len(normals)!=1 or len({c['submitter_id'] for c,s in linked})!=1:
                excluded['unresolved tumor-normal pair']+=1
                continue
            linked=[(c,s) for c,s in linked if s.get('tissue_type')=='Tumor']
        if len(linked)!=1 or (kind=='rna' and len(ids)!=1):
            excluded['ambiguous or missing file linkage']+=1
            continue
        c,s=linked[0]
        if (s.get('sample_type'),s.get('tissue_type'),s.get('tumor_descriptor'))!=('Primary Tumor','Tumor','Primary'):
            excluded['out of scope file / '+str(s.get('sample_type'))] +=1
            continue
        k=(c['submitter_id'],s['submitter_id'])
        diagnoses=[d for d in c.get('diagnoses',[]) if d.get('diagnosis_is_primary_disease') is True]
        if len(diagnoses)!=1:
            excluded['nonunique primary diagnosis']+=1
            continue
        d=diagnoses[0]
        if 'glioblastoma' not in d.get('primary_diagnosis','').lower() or d.get('classification_of_tumor')!='primary':
            excluded['not primary GBM']+=1
            continue
        criteria={'adult':(d.get('age_at_diagnosis') or -1)>=18*365.25,'prior_treatment':d.get('prior_treatment'),'type':s.get('specimen_type'),
                  'diagnosis':d['primary_diagnosis'],'morphology':d.get('morphology'),'preservation':s.get('preservation_method')}
        assert meta.setdefault(k,criteria)==criteria
        table[k][kind][x['file_id']]={'uuid':x['file_id'],'md5':x['md5sum'],'bytes':x['file_size'],
                                     'workflow':workflow,'workflow_version':x['analysis'].get('workflow_version')}
    reasons=Counter()
    eligible=Counter()
    candidates=[]
    for k,t in sorted(table.items()):
        if len(t['rna'])!=1 or len(t['dna'])!=1:
            reasons[f"RNA {len(t['rna'])} / DNA {len(t['dna'])}"]+=1
            continue
        eligible[k[0]]+=1
        candidates.append((k,t))
    rows=[]
    flags=Counter()
    for (cid,sid),t in candidates:
        if eligible[cid]!=1:
            reasons['multiple paired primaries']+=1
            continue
        m=meta[(cid,sid)]
        flag='adult untreated solid' if m['adult'] and m['prior_treatment']=='No' and m['type']=='Solid Tissue' else 'other or unknown history/material'
        flags[flag]+=1
        r,d=[next(iter(t[a].values())) for a in ('rna','dna')]
        keys=[digest(cid),digest([sid]),r['uuid'],d['uuid'],r['md5'],d['md5']]
        if len(set(keys))!=6 or set(keys)&seen:raise ValueError('Repeated identifier or digest across files or cohorts')
        seen.update(keys)
        rows.append(dict(case_sha256=digest(cid),specimen_sha256=digest([sid]),rna=r,dna=d,screen=flag,**m))
    assert len(rows)+sum(reasons.values())==len(table)
    # Test metadata availability only. Do not request any molecular values.
    tests=get(GDC+'cases',dict(filters=filt({'project.project_id':['HCMI-CMDC'],'primary_site':['Brain']}),
                               fields='submitter_id,follow_ups.molecular_tests.gene_symbol',size=1000),True)
    assert not tests.get('warnings'),tests.get('warnings')
    genes={digest(c['submitter_id']):{a.get('gene_symbol') for f in c.get('follow_ups',[])
                                     for a in f.get('molecular_tests',[])} for c in tests['data']['hits']}
    assert all(r['case_sha256'] in genes for r in rows)
    report['follow_up_gene_documentation_only']={g:sum(g in genes[r['case_sha256']] for r in rows) for g in ('IDH1','IDH2')}
    report['files_excluded_by_diagnosis']=excluded['not primary GBM']
    assert sum(excluded.values())+sum(len(files) for assays in table.values() for files in assays.values())==len(records)
    report.update(project='HCMI-CMDC',brain_files=len(records),excluded_files=excluded,primary_gbm_specimens_with_either_assay=len(table),
                  unpaired_or_ambiguous_specimens=reasons,unique_paired_patients=len(rows),eligibility=flags,
                  strata={k:Counter(str(x[k]) for x in rows) for k in ('diagnosis','morphology','preservation','prior_treatment','adult','type')},
                  idh_wildtype_confirmed_from_explicit_diagnosis=sum('wildtype' in x['diagnosis'].lower().replace('-','') for x in rows),
                  cptac_manifest_matches=0,manifest_sha256=digest(rows),files=rows,
                  caution='No direct cross-project person key. Nonmatching IDs and hashes cannot rule out re-enrollment. A GBM diagnosis alone does not establish IDH-wildtype. No expression, CN values, class balance or mixed-label counts checked.')
    return report
if __name__=='__main__':
    report=assess()
    print({k:v for k,v in report.items() if k not in ('queries','files')})
    (OUT/'trackA_finish_hcmi.json').write_text(json.dumps(report,indent=2)+'\n','utf8')
