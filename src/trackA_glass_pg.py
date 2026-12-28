"""Run pinned GLASS SQL on artificial intervals inside disposable in-memory PostgreSQL.

No patient file input. Supply the absolute package directory of @electric-sql/pglite.
Requires Node and the public methods cache from trackA_glass_sources.py.
"""
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

from trackA_glass_sources import CACHE, PINS, ROOT

OUT = ROOT/'output/trackA_glass_pg_2026-12-28.json'
DDL = """
CREATE SCHEMA variants;
CREATE SCHEMA biospecimen;
CREATE SCHEMA ref;
CREATE SCHEMA analysis;
CREATE TABLE biospecimen.aliquots (aliquot_barcode text PRIMARY KEY);
CREATE TABLE variants.gatk_seg (aliquot_barcode text, chrom int, pos int4range,
                               log2_copy_ratio numeric);
CREATE TABLE variants.titan_seg (aliquot_barcode text, chrom int, pos int4range,
                                cellular_prevalence numeric);
CREATE TABLE ref.driver_genes (gene_symbol text, has_cnv boolean);
CREATE TABLE ref.genes (gene_symbol text, chrom int, pos int4range);
CREATE TABLE ref.chr_arms (arm text, chrom int, pos int4range);
INSERT INTO ref.driver_genes VALUES ('artificial',true), ('not_selected',false);
INSERT INTO ref.genes VALUES ('artificial',9,'[100,200]'), ('not_selected',9,'[100,200]');
INSERT INTO ref.chr_arms SELECT i::text||'p', i, '[1,100000]'::int4range
FROM generate_series(1,10) AS i;
"""


def source(key):
    raw = (CACHE/(key+'.txt')).read_bytes()
    if hashlib.sha256(raw).hexdigest() != PINS[key]:
        raise ValueError('Unverified SQL')
    return raw.decode().strip().rstrip(';')


def views():
    # Select intermediate CTEs in addition to the unchanged final statements.
    seg = source('segments')
    arm = source('arms')
    gene = source('call_2025')
    if seg.count('SELECT * FROM seg_stats') != 1 or gene.count('\nSELECT\n') != 1:
        raise ValueError('Review upstream SQL')
    return [
        'CREATE VIEW analysis.gatk_seg_call AS '+seg.replace('SELECT * FROM seg_stats','SELECT * FROM call_cnv'),
        'CREATE VIEW analysis.gatk_seg_stats AS '+seg,
        'CREATE VIEW analysis.gatk_aneuploidy AS '+arm,
        'CREATE VIEW analysis.thresholds AS '+gene.rsplit('\nSELECT\n',1)[0]+'\nSELECT * FROM seg_stats_optimized',
        'CREATE VIEW analysis.calls AS '+gene,
    ]


def artificial():
    body = []
    for key,target,mode in [
        ('arm',.20,'arm'), ('pooled',.20,'pool'), ('ordinary',.65,'arm'),
        ('neutral',1.,'arm'), ('unknown_cut',.20,'few'),
        ('unknown_ordinary',.65,'few'), ('zero_cut',.05,'wide'), ('no_gene',None,'arm'),
        ('partial',.10,'arm'), ('amplified',1.9,'arm'),
        ('single_overlap',.20,'arm'), ('one_base',.20,'arm')]:
        parts = [(8, 1+i*1100, 1001+i*1100, v) for i,v in enumerate((.98, 1., 1.02))]
        losses = {'few':[], 'wide':[.04,.06,.8,.84]}.get(mode,[.56,.59,.62,.65])
        for i,v in enumerate(losses):
            ch = i+1 if mode=='pool' else 1
            parts.append((ch,1+i*1001,1001+i*1001,v))
        if key == 'partial':
            parts.extend([(9,100,190,target),(9,191,200,1.)])
        elif key == 'single_overlap':
            parts.append((9,100,115,target))
        elif key == 'one_base':
            parts.append((9,200,350,target))
        elif target is not None:
            parts.append((9,100,200,target))
        body.append((key,parts))
    return body


def inserts(body):
    # Inputs are generated locally. The SQL runner has no user-provided assay path.
    sql = []
    for name,parts in body:
        sql.append(f"INSERT INTO biospecimen.aliquots VALUES ('{name}');")
        for chrom,lo,hi,value in parts:
            sql.append(f"INSERT INTO variants.gatk_seg VALUES ('{name}',{chrom},"
                       f"int4range({lo},{hi},'[]'),{math.log2(value):.15f});")
    return '\n'.join(sql)

QUERY = """
SELECT a.aliquot_barcode AS fixture, c.hlvl_call, c.wcr::float8 AS ratio,
       t.hldel_thres::float8 AS deep, t.del_thres::float8 AS ordinary,
       t.amp_thres::float8 AS gain, stats.del_n::integer AS loss_segments,
       an.max_loss_arm_wmean::float8 AS arm_mean, an.max_loss_arm_n::integer AS arm_segments,
       c.gene_symbol IS NOT NULL AS row_present
FROM biospecimen.aliquots a
LEFT JOIN analysis.calls c USING(aliquot_barcode)
LEFT JOIN analysis.thresholds t USING(aliquot_barcode)
LEFT JOIN analysis.gatk_seg_stats stats USING(aliquot_barcode)
LEFT JOIN analysis.gatk_aneuploidy an USING(aliquot_barcode)
ORDER BY 1
"""

JS = r"""
const {PGlite} = require('@electric-sql/pglite')
const input = JSON.parse(require('fs').readFileSync(0, 'utf8'))
;(async () => {
  const db = new PGlite()
  try {
    for (const sql of input.setup) await db.exec(sql)
    const rows = (await db.query(input.query)).rows
    const pg = (await db.query('SHOW server_version')).rows[0].server_version
    let oneBase = 'no_error'
    await db.exec(input.single)
    try { await db.query('SELECT wcr FROM analysis.calls WHERE aliquot_barcode = \'one_base\'') }
    catch (err) { oneBase = err.code }
    console.log(JSON.stringify({pg,rows,oneBase}))
  } finally { await db.close() }
})().catch(e=>{console.error(e.code, e.message, e.position);process.exitCode=1})
"""


def run(folder):
    package = json.loads((folder/'package.json').read_text())
    if (package['name'],package['version']) != ('@electric-sql/pglite','0.3.14'):
        raise ValueError('Unexpected embedded PostgreSQL version')
    body = artificial()
    data = dict(setup=[DDL,inserts(body[:-1]),*views()], query=QUERY, single=inserts(body[-1:]))
    process = subprocess.run([shutil.which('node'), '-e', JS], cwd=folder.parents[2],
                             input=json.dumps(data), text=True, capture_output=True, timeout=300)
    if process.returncode:
        raise RuntimeError(process.stderr[-500:])
    result = json.loads(process.stdout)
    indexed = {r['fixture']: r for r in result['rows']}
    if len(indexed) != len(result['rows']) or set(indexed) != {k for k,_ in body[:-1]}:
        raise ValueError('Wrong output cardinality')
    return result, indexed


def verify(result, rows):
    expected = dict(arm=-2, pooled=-2, ordinary=-1, neutral=0, unknown_cut=-1,
                    unknown_ordinary=-1, zero_cut=-1, no_gene=None, partial=-2,
                    amplified=1, single_overlap=-2)
    calls = {k:v['hlvl_call'] for k,v in rows.items()}
    if calls != expected or result['oneBase'] != '22012':
        raise ValueError('Check SQL behavior')
    for name,r in rows.items():
        r['threshold_usable'] = bool(r['deep'] is not None and 0 < r['deep'] < r['ordinary'] <= r['gain'])
        r['candidate_class'] = (int(r['hlvl_call'] == -2) if r['threshold_usable']
                                and r['row_present'] and r['hlvl_call'] is not None else None)
    a,b = rows['ordinary'],rows['unknown_ordinary']
    if (a['ratio'],a['hlvl_call']) != (b['ratio'],b['hlvl_call']) or (
            a['candidate_class'],b['candidate_class']) != (0,None):
        raise ValueError('Counterexample was not reproduced')
    if rows['zero_cut']['deep'] != 0 or rows['unknown_cut']['deep'] is not None:
        raise ValueError('Bad threshold simulation')
    if not math.isclose(rows['partial']['ratio'],(90*.1+9)/99):
        raise ValueError('Unexpected overlap weighting')
    if rows['arm']['arm_mean'] >= .9 or rows['pooled']['arm_mean'] < .9:
        raise ValueError('No arm vs pooled contrast')
    return dict(scope='Artificial intervals only. No estimates of GLASS frequency, accuracy or assay quality.',
                engine=result['pg'], pglite='0.3.14', sha256=PINS,
                assumptions='PostgreSQL numeric log2 ratios, inclusive int4range inserts, arbitrary positions.',
                cases=len(rows)+1, fixtures=rows, one_base_isolated_sqlstate=result['oneBase'],
                ordinary_and_unavailable_share_ratio_and_call=True,
                limit='Schema, coordinates, arm map and production release still need original provenance. Candidate class tests threshold handling only.')


if __name__ == '__main__':
    report = verify(*run(Path(sys.argv[1]).resolve()))
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    checked = json.loads(OUT.read_text())
    print(checked['cases'], checked['one_base_isolated_sqlstate'])
    for k in ['ordinary','unknown_ordinary','arm','pooled','zero_cut','partial']:
        print(k, checked['fixtures'][k])
