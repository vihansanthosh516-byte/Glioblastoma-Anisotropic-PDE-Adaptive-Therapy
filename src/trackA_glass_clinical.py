import csv, sys, json
from pathlib import Path


def index(path, fields, width):
    records = {}
    with open(path, encoding='utf-8-sig', newline='') as f:
        rows = csv.reader(f)
        header = next(rows)
        ids = [header.index(k) for k in fields.split()]
        for row in rows:
            vals = tuple(row[i].strip() for i in ids)
            key = vals[:width]
            if not all(key) or (width == 2 and key[1] != key[0] + '-TP'):
                continue
            if key in records and records[key] != vals[width:]:
                raise ValueError('Conflicting metadata')
            records[key] = vals[width:]
    return records


def collect(files):
    pairs, surgeries, cases = files
    s = index(surgeries, 'case_barcode sample_barcode surgery_number histology grade idh_status who_classification surgery_indication', 2)
    c = index(cases, 'case_barcode case_project case_source', 1)
    out = []
    with open(pairs, encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f):
            if r['sample_type'] != 'TP':
                continue
            case, sample = r['case_barcode'], r['sample_barcode']
            base = sample + '-' + r['aliquot_portion'].zfill(2)
            tech = r['dna_barcode'].split('-')[-2]
            assert sample == case+'-TP' and tech in ('WGS','WXS')
            assert r['dna_barcode'].startswith(base+'D-'+tech+'-')
            assert r['rna_barcode'].startswith(base+'R-RNA-')
            out.append((case, tech, *s.get((case, sample), ('missing',)*6),
                        *c.get((case,), ('missing',)*2)))
    return out


def audit(rows):
    assert len(rows) == len({r[:2] for r in rows})
    result = {}
    for platform in ('WGS', 'WXS', 'either'):
        group = [r for r in rows if platform in ('either', r[1])]
        hist = [r for r in group if r[3] == 'Glioblastoma']
        broad = [r for r in group if r[3] == 'Glioblastoma' or r[6].startswith('Glioblastoma')]
        def n(block):
            return len({r[0] for r in block})
        def non_tcga(block):
            return [r for r in block if r[8] in ('GLSS', 'OLIG') and not r[0].startswith('TCGA')]
        result[platform] = dict(primary=n(group), missing_join=n([r for r in group if 'missing' in r]),
            tcga=n([r for r in group if r[8]=='TCGA']), histology_gbm=n(hist),
            histology_or_who_gbm=n(broad), grade_iv=n([r for r in group if r[4]=='IV']),
            non_tcga_histology_gbm=n(non_tcga(hist)),
            non_tcga_histology_or_who_gbm=n(non_tcga(broad)),
            non_tcga_histology_gbm_idhwt=n([r for r in non_tcga(hist) if r[5]=='IDHwt']),
            non_tcga_histology_gbm_first_surgery=n([r for r in non_tcga(hist) if r[2]=='1']))
    return dict(sources=['syn69931152','syn69931127','syn69931132'], counts=result,
                minimum=50, rule='paper/trackA_a23_prereg_R_2026-12-12.md',
                limits='Descriptive only. GLSS and OLIG are not proof of independence. No pretreatment, workflow, gene or outcome verification.')


if __name__ == '__main__':
    report = audit(collect(sys.argv[1:]))
    output = Path(__file__).resolve().parents[1]/'output/trackA_glass_clinical_2026-12-26.json'
    output.write_text(json.dumps(report, indent=2)+'\n')
    print(json.loads(output.read_text())['counts'])
