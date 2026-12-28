"""Outcome-free checks of the GLASSx gene call CASE expression and study eligibility."""
import json
from pathlib import Path
import sqlite3

SQL_SOURCE = "https://raw.githubusercontent.com/fsvarn/GLASSx/a6eb018aa0902862eb89cc42dc5b61acfae03a70/sql/cnv/cnv_by_gene_gatk.sql"


def classify(wcr, deep, deletion=0.9, amplification=1.1, high=1.5):
    # Ordered CASE from GLASSx. Thresholds are fixture inputs, never fitted here.
    with sqlite3.connect(':memory:') as db:
        call = db.execute("""SELECT CASE
            WHEN :w >= :d AND :w <= :a THEN 0
            WHEN :w < :h THEN -2
            WHEN :w < :d THEN -1
            WHEN :w > :b THEN 2
            WHEN :w > :a THEN 1 ELSE NULL END""",
            dict(w=wcr, d=deletion, a=amplification, b=high, h=deep)).fetchone()[0]
    eligible = (call is not None and deep is not None and deletion is not None
                and amplification is not None and wcr is not None and wcr >= 0
                and 0 < deep < deletion <= amplification)
    return call, int(call == -2) if eligible else None


def audit():
    tests = [
        ('below', .39, .4, -2, 1), ('equal', .4, .4, -1, 0),
        ('ordinary_loss', .6, .4, -1, 0), ('lower_neutral', .9, .4, 0, 0),
        ('upper_neutral', 1.1, .4, 0, 0), ('gain', 1.2, .4, 1, 0),
        ('high_gain', 1.6, .4, 2, 0), ('null_threshold', .1, None, -1, None),
        ('zero_threshold', .1, 0, -1, None), ('no_ratio', None, .4, None, None),
        ('inverted_threshold', .95, 1, 0, None),
        ('partial_example', (9*.1 + 1*1)/10, .4, -2, 1)]
    output = {}
    for name,w,h,raw,label in tests:
        result = classify(w,h)
        if result != (raw,label):
            raise ValueError(name)
        output[name] = dict(wcr=w, deep=h, source_case=result[0], proposed_label=result[1])
    return dict(sql=SQL_SOURCE, fixtures=output, passed=len(output),
                scope='Synthetic CASE branch checks only. No source database, full SQL reproduction or patient validation.')


if __name__ == '__main__':
    path = Path(__file__).resolve().parents[1]/'output/trackA_glass_call_fixture_2026-12-28.json'
    path.write_text(json.dumps(audit(), indent=2)+'\n')
    check = json.loads(path.read_text())
    print(check['passed'], check['fixtures']['null_threshold'], check['fixtures']['partial_example'])
