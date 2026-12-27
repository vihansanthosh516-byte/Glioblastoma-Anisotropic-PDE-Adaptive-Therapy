"""GLASS exome feasibility only. No assay values or participant identifiers exported."""
import sys
import json
import math
from collections import Counter
from pathlib import Path
from trackA_glass_clinical import collect


def screen(rows):
    pools = {}
    for tech in ('WXS', 'WGS'):
        eligible = [r for r in rows if r[1] == tech and r[3] == 'Glioblastoma'
                    and r[8] in ('GLSS', 'OLIG') and not r[0].startswith('TCGA')]
        if len(eligible) != len({r[0] for r in eligible}):
            raise ValueError('Resolve duplicate primary samples first')
        pools[tech] = eligible
    results = {}
    for name, predicate in (
        ('histology', lambda r: True),
        ('first_surgery', lambda r: r[2] == '1'),
        ('first_grade_IV_IDHwt', lambda r: r[2] == '1' and r[4] == 'IV' and r[5] == 'IDHwt')):
        ex = [r for r in pools['WXS'] if predicate(r)]
        whole = {r[0] for r in pools['WGS'] if predicate(r)}
        overlap = len({r[0] for r in ex} & whole)
        groups = Counter(r[9] for r in ex)
        results[name] = dict(exome=len(ex), genome=len(whole), shared_cases=overlap,
                             exome_only=len(ex)-overlap, source_codes=len(groups),
                             remaining_if_largest_source_removed=len(ex)-max(groups.values(), default=0),
                             hypothetical_upper_discordance_if_none=1-0.05**(1/overlap) if overlap else None)
    return dict(source=['syn69931152','syn69931127','syn69931132'], screens=results,
                historical_minimum=50, historical_per_class=15,
                rule='paper/trackA_a23_prereg_R_2026-12-12.md',
                illustrative_pairs_for_upper_10pct=math.ceil(math.log(.05)/math.log(.9)),
                caveat='One-sided exact 95% binomial bound assuming zero disagreements in independent representative pairs. No concordance measured. Source codes may not denote sites.')


if __name__ == '__main__':
    result = screen(collect(sys.argv[1:]))
    out = Path(__file__).resolve().parents[1]/'output/trackA_glass_exome_2026-12-26.json'
    out.write_text(json.dumps(result, indent=2)+'\n')
    print(json.loads(out.read_text())['screens'])
