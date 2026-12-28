"""Collect only pinned public code, public documentation and Synapse file/table metadata."""
import argparse
import concurrent.futures
import re
import hashlib
import json
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3.util import Retry

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'output/trackA_glass_sources_2026-12-28.json'
CACHE = Path.home() / 'Downloads' / 'trackA_glass_public_sources'
CURRENT = 'https://raw.githubusercontent.com/verhaaklab/glass-idh/6bdd729218748b59e391511a94bb6c1c32da31ce/preprocessing_pipeline/'
OLD = 'https://raw.githubusercontent.com/fsvarn/GLASSx/a6eb018aa0902862eb89cc42dc5b61acfae03a70/sql/cnv/cnv_by_gene_gatk.sql'
SYN = 'https://repo-prod.prod.sagebase.org/repo/v1'
NAMES = {
    'call_2022': OLD,
    'call_2025': CURRENT+'sql/cnv/cnv_by_gene_gatk.sql',
    'segments': CURRENT+'sql/cnv/recapseg_postgres.sql',
    'arms': CURRENT+'sql/cnv/taylor_aneuploidy.sql',
    'rna': CURRENT+'snakemake/kallisto.smk',
    'rna_env': CURRENT+'envs/kallisto.yaml',
    'gene_tpm': CURRENT+'sql/expression/gene_tpm.sql',
    'rna_filter': CURRENT+'sql/expression/rna_silver_set.sql',
    'qc': SYN+'/entity/syn69930911/column',
    'rna_qc': SYN+'/entity/syn69930928/column',
    'dictionary': SYN+'/entity/syn17038081/wiki/585717',
    'pipelines': SYN+'/entity/syn17038081/wiki/585707'
}


def session():
    s = requests.Session()
    retry = Retry(total=3, backoff_factor=1, status_forcelist=[429, 502, 503, 504],
                  allowed_methods={'GET', 'POST'})
    s.mount('https://', HTTPAdapter(max_retries=retry))
    return s


def retrieve(key, refresh=False):
    path = CACHE / (key+'.txt')
    if path.exists() and not refresh:
        return path.read_bytes().decode('utf-8')
    with session() as s:
        if key == 'listing':
            items = []
            params = {'parentId':'syn26465623', 'includeTypes':['file','folder']}
            for _ in range(30):
                r = s.post(SYN+'/entity/children', json=params, timeout=(15, 45))
                r.raise_for_status()
                page = r.json()
                items.extend((x['id'], x['name']) for x in page['page'])
                if not page.get('nextPageToken'):
                    break
                params['nextPageToken'] = page['nextPageToken']
            else:
                raise ValueError('Incomplete listing')
            raw = json.dumps(sorted(items))
        else:
            r = s.get(NAMES[key], timeout=(15,45))
            r.raise_for_status()
            if key in ('dictionary', 'pipelines'):
                raw = r.json()['markdown']
            elif key in ('qc','rna_qc'):
                raw = json.dumps([x['name'] for x in r.json()['results']])
            else:
                raw = r.content.decode('utf-8')
        if not raw.strip() or '<html' in raw[:200].lower():
            raise ValueError('Unexpected response')
        path.write_text(raw, encoding='utf-8', newline='')
        return raw


def fetch(refresh=False):
    CACHE.mkdir(exist_ok=True)
    data = {}
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        jobs = {pool.submit(retrieve, key, refresh):key for key in [*NAMES, 'listing']}
        for job in concurrent.futures.as_completed(jobs):
            key = jobs[job]
            try:
                data[key] = job.result()
                print(key, len(data[key]), flush=True)
            except Exception as exc:
                print(key, type(exc).__name__, str(exc)[:120], flush=True)
    if set(data) != set(NAMES) | {'listing'}:
        raise RuntimeError('Incomplete source verification')
    return data


PINS = {
    'segments': '59d89c26803cad1dcbe69903baa42d33aea9320228e98da52aff6988951ca32b',
    'arms': '0e97d0fdbdea2671862fa30d52d8b2ab9e7ebed33ee5558e34f60ef445fc582a',
    'call_2025': '6a30f6cb1c18192601e53e29002589a64d030911ae73bfd60840678f544c82d3',
    'call_2022': '6a30f6cb1c18192601e53e29002589a64d030911ae73bfd60840678f544c82d3',
}


def audit(data):
    digests = {k:hashlib.sha256(v.encode()).hexdigest() for k,v in data.items()}
    if not all(digests[k] == h for k,h in PINS.items()):
        raise ValueError('Source drift')
    dictionary = data['dictionary'].replace('\r\n','\n').split('#### gene_copy_number',1)
    if len(dictionary) != 2:
        raise ValueError('Review data dictionary formatting')
    section = dictionary[1].split('\n###',1)[0]
    fields = re.findall(r'^([a-z_]+):', section, re.M)
    if 'hlvl_call' not in fields or '-2 = likely homozygous' not in section:
        raise ValueError('Definition changed')
    catalog = dict(json.loads(data['listing']))
    desired = ['syn69962258','syn69961520','syn69961521','syn71730743','syn71730746']
    if catalog.get('syn69962258') != 'variants.gene_copy_number.csv.gz':
        raise ValueError('Check current release')
    qc = {k:[f for f in json.loads(data[k]) if f.endswith('_exclusion')] for k in ('qc','rna_qc')}
    if len(qc['qc']) != 4 or len(qc['rna_qc']) != 2:
        raise ValueError('Review QC definitions')
    return dict(project='syn17038081', folder='syn26465623', normalized_metadata_sha256=digests,
        public_sources=NAMES, listed={k:catalog[k] for k in desired},
        aliases=dict(dna_qc='syn69930911', rna_qc='syn69930928', gatk_segments='syn69930913'),
        exclusion_columns=qc, documented_gene_fields=fields,
        documented_deep_threshold='hldel_thres' in fields,
        code_equal=data['call_2025']==data['call_2022'],
        restricted_gene_set='WHERE has_cnv IS TRUE' in data['call_2025'],
        documents_incomplete_gene_coverage='not all genes are quantified' in section,
        rna_pipeline=dict(kallisto=re.search(r'kallisto=([0-9.]+)',data['rna_env'])[1],
                          strand_from_manifest='getStranded' in data['rna'],
                          configurable_index='config[kallisto_idx]' in data['rna'],
                          sums_transcripts='sum(tpm.tpm)' in data['gene_tpm']),
        limit='Catalog, public dictionary and code only. No file headers or values examined. The SQL does not prove which products were exported.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--refresh', action='store_true', help='Retrieve fresh public metadata')
    report = audit(fetch(parser.parse_args().refresh))
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    check = json.loads(OUT.read_text())
    print({k:v for k,v in check.items() if k not in ('public_sources','normalized_metadata_sha256')})
