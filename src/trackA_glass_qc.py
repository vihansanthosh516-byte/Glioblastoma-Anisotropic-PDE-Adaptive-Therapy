"""Blinded eligibility. Never read molecular values, survival, comments or QC reasons."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path

from trackA_glass_clinical import collect

OUT = Path(__file__).resolve().parents[1] / 'output'
DNA = ('fingerprint_exclusion','coverage_exclusion','cnv_exclusion','clinical_exclusion')
RNA = ('fingerprint_exclusion','clinical_exclusion')
OK = 'allow'
LIMIT = 50


def read_flags(path, fields):
    result = {}
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.reader(stream)
        header = next(reader)
        needed = ('aliquot_barcode', *fields)
        if any(header.count(k) != 1 for k in needed):
            raise ValueError('QC header missing or duplicated')
        indexes = [header.index(k) for k in needed]
        for row in reader:
            key, *labels = (row[i].strip() for i in indexes)
            if not key or key in result:
                raise ValueError('Empty or duplicate QC key')
            if any(x not in {'allow','review','block','','NA'} for x in labels):
                raise ValueError('Undocumented QC label')
            result[key] = tuple(labels)
    return result


def status(flags):
    if flags is None:
        return 'missing_row'
    for x in ('block','review'):
        if x in flags:
            return x
    if not flags or any(x != OK for x in flags):
        return 'missing_flag'
    return OK


def join(rows, dna, rna):
    # Name and keep both independent QC decisions. Avoid sequential exclusion bias.
    disposition = Counter()
    retained = Counter()
    incomplete = Counter()
    for d,r,src in rows:
        a,b = dna.get(d), rna.get(r)
        x,y = status(a),status(b)
        disposition[(x,y)] += 1
        for side,fields,flags in [('DNA',DNA,a),('RNA',RNA,b)]:
            if flags is not None:
                if len(fields) != len(flags):
                    raise ValueError('Wrong QC dimensions')
                for k,v in zip(fields,flags):
                    if v != OK:
                        incomplete[side+'_'+k] += 1
        if x == y == OK:
            retained[src] += 1
    n = sum(retained.values())
    return dict(before=len(rows), both_allow=n,
                qc_combinations={x+'/'+y:c for (x,y),c in sorted(disposition.items())},
                non_allow_in_present_rows=dict(sorted(incomplete.items())),
                largest_source_removed=n-max(retained.values(),default=0),
                reaches_count_floor=n>=LIMIT,
                still_needed='Pretreatment, independence, RNA compatibility, valid DNA thresholds and both class minima.')


def fixtures():
    rows = [('D'+str(i),'R'+str(i),'group') for i in range(7)]
    d = {'D'+str(i):(OK,)*4 for i in range(6)}
    r = {'R'+str(i):(OK,)*2 for i in range(7)}
    d['D1'] = (OK,'review',OK,OK)
    d['D2'] = (OK,'review','block',OK)
    d['D3'] = (OK,'',OK,OK)
    r['R4'] = ('block',OK)
    r['R5'] = (OK,'review')
    report = join(rows,d,r)
    expect = {'allow/allow','review/allow','block/allow','missing_flag/allow',
              'allow/block','allow/review','missing_row/allow'}
    if set(report['qc_combinations']) != expect or report['both_allow'] != 1:
        raise AssertionError('QC mismatch')
    if join(rows[::-1],d,r) != report or join(rows,{},r)['both_allow'] != 0:
        raise AssertionError('Ordering or missing QC failed')
    return report


def cohort(paths):
    rows = collect(paths)
    use = {}
    for case,tech,surgery,histology,grade,idh,_,indication,project,source in rows:
        if (tech=='WXS' and surgery=='1' and histology=='Glioblastoma' and grade=='IV'
                and idh=='IDHwt' and project in ('GLSS','OLIG') and not case.startswith('TCGA')):
            if case in use or not source or source in ('NA','missing'):
                raise ValueError('Review duplicates or unknown source')
            use[case] = (source,indication)
    patients = {}
    with paths[0].open(encoding='utf-8-sig', newline='') as stream:
        for rec in csv.DictReader(stream):
            case = rec['case_barcode']
            d, r = rec['dna_barcode'],rec['rna_barcode']
            if case not in use or rec['sample_type'] != 'TP' or d.split('-')[-2] != 'WXS':
                continue
            base = case+'-TP-'+rec['aliquot_portion'].zfill(2)
            if (case in patients or rec['sample_barcode'] != case+'-TP' or
                    not d.startswith(base+'D-WXS-') or not r.startswith(base+'R-RNA-')):
                raise ValueError('Ambiguous portion')
            patients[case] = (d,r,use[case][0])
    n = len(patients)
    if set(patients)!=set(use) or any(len({x[i] for x in patients.values()})!=n for i in (0,1)):
        raise ValueError('Non-unique or missing link')
    prior = json.loads((OUT/'trackA_glass_exome_2026-12-26.json').read_text())
    if n != prior['screens']['first_grade_IV_IDHwt']['exome']:
        raise ValueError('Metadata cohort drift')
    indications = Counter('therapeutic' if v=='Therapeutic' else
                          'unknown' if v in ('NA','missing','') else 'other' for _,v in use.values())
    return list(patients.values()),dict(sorted(indications.items()))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('tables', type=Path, nargs=3, help='Analyte, surgeries, cases CSVs in order')
    parser.add_argument('--dna-qc',type=Path)
    parser.add_argument('--rna-qc',type=Path)
    args = parser.parse_args()
    if bool(args.dna_qc) != bool(args.rna_qc):
        parser.error('Need both independent QC exports')
    rows, indications = cohort(args.tables)
    report = dict(scope='First-surgery grade IV IDHwt GBM WXS/RNA metadata, GLSS/OLIG only',
                  source='trackA_glass_sources_2026-12-28.json', cases=len(rows),
                  indication=indications, maximum_attrition_before_count_failure=len(rows)-LIMIT,
                  minimum=LIMIT, synthetic=fixtures(), actual_qc=None,
                  caution='Indication and surgery order cannot certify prior treatment. Do not infer provisional eligibility from missing data.')
    name = 'preflight'
    if args.dna_qc:
        report['actual_qc'] = join(rows,read_flags(args.dna_qc,DNA),read_flags(args.rna_qc,RNA))
        name = 'joint'
    output = OUT/f'trackA_glass_qc_{name}_2026-12-28.json'
    output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.loads(output.read_text()))


if __name__ == '__main__':
    main()
