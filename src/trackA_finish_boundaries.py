"""Discovery-only marginal DNA state and RNA availability checks. No model fit or confirmation."""
from pathlib import Path
from collections import Counter
import json
import csv
import sys
import numpy as np
from trackA_a23_rna import roster,verified,LOCK
from trackA_a23_labels import decode, HEADER
from trackA_a23_cache import load

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'output'
SYMBOLS=['MIR31HG','MTAP','CDKN2A-DT','CDKN2A','CDKN2B-AS1','CDKN2B']
def state(row):
    if len(row)!=8:
        return 'failed'
    try:
        middle,lo,hi=[int(z) for z in row[5:8]]
        if not 0<=lo<=middle<=hi:raise ValueError('inconsistent')
    except ValueError:return 'failed'
    if hi==0:return 'Z'
    if lo>0:return 'R'
    return 'M0' if middle==0 else 'M1+'

def run(cache):
    if not __debug__:
        raise RuntimeError('Checks may not be disabled')
    assert (cache/('rna-'+LOCK[:16])/'hashes.json').exists()
    gene,_,x,_=load(cache)
    roster_rows=roster()
    assert len(roster_rows)==len(x)
    dna=[]
    positions={}
    for z in roster_rows:
        path=cache/'dna-dev'/z['dna']['uuid']
        assert verified(path,z['dna'])
        match={}
        with path.open(encoding='utf8') as s:
            rows=csv.reader(s,delimiter='\t')
            assert next(rows)==HEADER
            for r in rows:
                assert len(r)==8
                if r[1] not in SYMBOLS:continue
                assert r[2]=='chr9' and r[1] not in match
                region=(r[0].split('.')[0],int(r[3]),int(r[4]))
                assert positions.setdefault(r[1],region)==region
                match[r[1]]=state(r)
        assert set(match)==set(SYMBOLS)
        call=decode(path)[0]
        expected={'zero':{'Z'},'one':{'R'},'two':{'R'},'retained':{'R'},'mixed':{'M0','M1+'}}
        assert call in expected and match['CDKN2A'] in expected[call]
        dna.append(match)
    detect={}
    for k in SYMBOLS:
        idx=gene.index.get_loc(positions[k][0])
        assert gene.iloc[idx].gene_name==k
        vals=x[:,idx]
        assert np.isfinite(vals).all() and (vals>=0).all()
        detect[k]={'any_tpm':int((vals>0).sum()),'at_least_one_tpm':int((vals>=1).sum())}
    cross=Counter()
    groups=Counter()
    for r in dna:
        flag=r['CDKN2A']
        left,right=r['MTAP'],r['CDKN2B']
        cross[(flag,left,right)]+=1
        groups[flag]+=1
    qc=json.loads((OUT/'trackA_a23_discovery_qc.json').read_text('utf8'))
    assert groups['Z']==qc['positive'] and groups['R']==qc['negative'] and groups['M0']+groups['M1+']==qc['excluded']
    return {'purpose':'Measurement opportunity, frozen discovery only. No fitting or validation.',
            'source':'PDC000204','manifest_sha256':LOCK,'specimens':len(dna),'confirmation_accessed':False,
            'coordinates_grch38':positions,'expression_coverage':detect,
            'states':{'Z':'all zero','M0':'mixed with zero reported gene copy number','M1+':'mixed with positive reported gene copy number','R':'minimum at least one','failed':'invalid or missing'},
            'state_counts':{k:Counter(r[k] for r in dna) for k in SYMBOLS},
            'joint_counts':[dict(target=k,MTAP=l,CDKN2B=r,n=count) for (k,l,r),count in sorted(cross.items())],
            'distinct_patients_with_mixed_any_locus':sum(any(s.startswith('M') for s in r.values()) for r in dna),
            'disclaimer':'Gene rows can overlap. Neighboring states and specimens from the same patient are not independent validation. Mixed status does not identify a breakpoint, clone proportion or transcript. Expression was checked for availability only.'}
if __name__=='__main__':
    result=run(Path(sys.argv[1]))
    (OUT/'trackA_finish_boundaries.json').write_text(json.dumps(result,indent=2)+'\n','utf8')
    print(result['state_counts'],result['expression_coverage'],result['distinct_patients_with_mixed_any_locus'])
