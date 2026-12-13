"""GLASS public metadata only. No DNA/RNA assay files, purity values, TCGA clinical rows or survival."""
from collections import Counter,defaultdict
from pathlib import Path
import datetime as dt
import json
import hashlib
import re
import time
import requests

OUT=Path(__file__).resolve().parents[1]/'output'/'trackA_finish_glass.json'
REV='86690e1ed9752b1dcd50b5657f5f05eafa4b6b78'
RAW='https://raw.githubusercontent.com/cBioPortal/datahub/'+REV+'/public/difg_glass/'
API='https://www.cbioportal.org/api/studies/difg_glass/clinical-data/fetch'
AUDIT=[]
def fingerprint(ids):
    return hashlib.sha256('\n'.join(sorted(ids)).encode()).hexdigest()

def fetch(url,payload=None):
    for attempt in range(3):
        try:
            r=requests.get(url,timeout=25) if payload is None else requests.post(url,json=payload,timeout=25)
            r.raise_for_status()
            log={'url':url,'bytes':len(r.content),'sha256':hashlib.sha256(r.content).hexdigest(),'http':r.status_code}
            AUDIT.append(log)
            if payload:
                log.update(attributes=payload['attributeIds'],ids_requested=len(payload['ids']),
                           ids_sha256=fingerprint(payload['ids']),returned=len(r.json()))
            return r
        except requests.RequestException:
            if attempt==2:raise
            time.sleep(2)
def ids(name):
    r=fetch(RAW+'case_lists/cases_'+name+'.txt')
    row,=[x for x in r.text.splitlines() if x.startswith('case_list_ids:')]
    # The public assay index contains several sources. Only GLSS accessions
    # enter the metadata query. Reject any others before clinical lookup.
    result=[i for i in row.split(':',1)[1].split() if i.startswith('GLSS-')]
    assert len(result)==len(set(result))
    AUDIT[-1]['returned_GLSS']=len(result)
    return set(result)
def clinical(names,attrs,unit):
    assert all(x.startswith('GLSS-') for x in names)
    key={'SAMPLE':'sampleId','PATIENT':'patientId'}[unit]
    rows=defaultdict(dict)
    for x in fetch(API+'?clinicalDataType='+unit,{'ids':sorted(names),'attributeIds':attrs}).json():
        subject=x[key]
        a=x['clinicalAttributeId']
        assert a in attrs and subject in names and a not in rows[subject]
        rows[subject][a]=x['value']
        rows[subject]['case']=x['patientId']
    return rows

def build():
    out=dict(utc=dt.datetime.now(dt.timezone.utc).isoformat(),audit=AUDIT,study='difg_glass',revision=REV,
             attribution='Varn et al. (2022), Malta et al. (2023), GLASS Consortium via cBioPortal Datahub. ODbL 1.0. Aggregate metadata only.',
             license=RAW+'LICENSE',assays_opened=False)
    dna=ids('cna')
    rna=ids('RNA_Seq_mRNA')
    primaries={k for k in dna&rna if k.endswith('-TP')}
    meta=clinical(primaries,['SAMPLE_TYPE','HISTOLOGY','TUMOR_GRADE','IDH_STATUS','TUMOR_CLASSIFICATION',
                            'DNA_ALIQUOT_BARCODE','RNA_ALIQUOT_BARCODE','ONCOTREE_CODE'],'SAMPLE')
    assert set(meta)==primaries
    people={v['case'] for v in meta.values()}
    assert len(people)==len(primaries)
    clinical_ids=clinical(people,['AGE','CASE_PROJECT'],'PATIENT')
    assert set(clinical_ids)==people
    counts=Counter()
    source=Counter()
    workflows=Counter()
    def check_age(text):
        try:return float(text)>=18
        except (TypeError,ValueError):return False
    retained=set()
    for name,m in sorted(meta.items()):
        patient=clinical_ids[m['case']]
        if 'TCGA' in patient.get('CASE_PROJECT','').upper() or m.get('SAMPLE_TYPE')!='Tumor Primary':continue
        counts['primary']+=1
        if m.get('HISTOLOGY')!='Glioblastoma' or m.get('TUMOR_GRADE')!='IV':continue
        counts['primary_gbm_grade_iv']+=1
        if m.get('IDH_STATUS')!='IDHwt':continue
        counts['idh_wt']+=1
        if not check_age(patient.get('AGE')):continue
        counts['adult']+=1
        left=m.get('DNA_ALIQUOT_BARCODE','')
        right=m.get('RNA_ALIQUOT_BARCODE','')
        if not all(x.startswith(name+'-') for x in (left,right)):continue
        counts['both_barcode_sample_prefixes']+=1
        # Additional conservative check for equal numeric token before
        # nucleic acid letter. Same token cannot prove same physical piece.
        d=re.fullmatch(re.escape(name)+r'-(\d\d)D-(WXS|WGS)-.+',left)
        r=re.fullmatch(re.escape(name)+r'-(\d\d)R-RNA-.+',right)
        if not (d and r and d[1]==r[1]):continue
        counts['matching_numeric_tokens']+=1
        retained.add(name)
        workflows[d[2]]+=1
        source[m.get('TUMOR_CLASSIFICATION','missing')]+=1
    out.update(dna_index_glss=len(dna),rna_index_glss=len(rna),common_glss=len(dna&rna),
               common_times=Counter(x.split('-')[-1] for x in dna&rna),common_tp=len(primaries),counts=counts,
               final_workflows=workflows,classification=source,final_id_sha256=fingerprint(retained),
               cautions=['TP indicates primary surgery. Exact treatment history and aliquot identity need independent evidence.',
                         'The cBioPortal discrete CNA profile and GATK segment metadata do not certify integer whole-gene zero. Counts are upper bounds before reference linkage, participant overlap and assay QC.',
                         'Same numeric token is a conservative proxy and has not been established as a physical tissue portion identifier. The live clinical API may change independently of the versioned case lists.',
                         'The cohort selects patients with multiple surgeries. It cannot represent all initial GBM resections without transport assumptions.'])
    return out
if __name__=='__main__':
    results=build()
    OUT.write_text(json.dumps(results,indent=2)+'\n','utf8')
    print(results['counts'],results['final_workflows'],results['classification'])
