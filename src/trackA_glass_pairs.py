"""Aggregate GLASS analyte metadata only. No assay files or patient identifiers exported."""
import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path


def audit(rows):
    counts = Counter()
    pairs = {'WGS': Counter(), 'WXS': Counter()}
    cases = set()
    primary = set()
    for row in rows:
        case, sample, dna, rna, kind, portion = (
            row[k].strip() for k in ('case_barcode', 'sample_barcode', 'dna_barcode',
                                     'rna_barcode', 'sample_type', 'aliquot_portion'))
        if not case or not re.fullmatch('TP|R[0-9]+', kind):
            raise ValueError('Check case and sample type')
        cases.add(case)
        counts[kind] += 1
        if kind != 'TP':
            continue
        primary.add(case)
        if sample != case + '-TP' or not portion.isdigit():
            continue
        prefix = re.escape(sample + '-' + portion.zfill(2))
        d = re.fullmatch(prefix + r'D-(WGS|WXS)-[A-Za-z0-9]+', dna)
        r = re.fullmatch(prefix + r'R-RNA-[A-Za-z0-9]+', rna)
        if d and r:
            pairs[d[1]][case] += 1
    w, x = pairs.values()
    return dict(source='https://www.synapse.org/Synapse:syn69931152/tables/',
                rows=sum(counts.values()), by_type=dict(counts), cases=len(cases),
                primary_cases=len(primary), matched_primary_cases=len(w.keys() | x.keys()),
                unmatched_primary_rows=counts['TP']-sum(w.values())-sum(x.values()),
                both_assays_cases=len(w.keys() & x.keys()),
                matched={k:dict(rows=sum(v.values()), cases=len(v),
                                single_pair_cases=sum(n == 1 for n in v.values()))
                         for k,v in pairs.items()},
                minimum=50, minimum_per_class=15, rule='paper/trackA_a23_prereg_R_2026-12-12.md',
                limits='Barcode agreement only. No histology, treatment, overlap, workflow, QC or label verification.')


if __name__ == '__main__':
    with Path(sys.argv[1]).open(encoding='utf-8-sig', newline='') as f:
        report = audit(csv.DictReader(f))
    path = Path(__file__).resolve().parents[1]/'output/trackA_glass_pairs_2026-12-26.json'
    path.write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    print(json.loads(path.read_text()))
