"""Check public ENA sequencing metadata only, never fetch reads."""
import csv
import json
from pathlib import Path
import requests
from requests.adapters import HTTPAdapter

session = requests.Session()
session.mount('https://', HTTPAdapter(max_retries=2))
url = 'https://www.ebi.ac.uk/ena/portal/api/filereport'
from collections import Counter
from concurrent.futures import ThreadPoolExecutor


def inspect(project):
    params = dict(accession=project, result='read_run', format='tsv',
                  fields='study_accession,run_accession,sample_accession,library_strategy,library_layout,fastq_ftp,fastq_bytes,fastq_md5')
    r = session.get(url, params=params, timeout=45)
    r.raise_for_status()
    rows = list(csv.DictReader(r.text.splitlines(), delimiter='\t'))
    if not rows:
        raise ValueError('Missing project')
    valid = []
    for x in rows:
        links = x['fastq_ftp'].split(';')
        hashes = x['fastq_md5'].split(';')
        sizes = x['fastq_bytes'].split(';')
        if (all(links) and all(len(h)==32 for h in hashes) and all(i.isdigit() for i in sizes)
                and len(links)==len(hashes)==len(sizes)):
            valid.append(x)
    def samples(strategy):
        return {x['sample_accession'] for x in valid if x['library_strategy']==strategy}
    return dict(source=r.url, runs=len(rows), listed=dict(Counter(x['library_strategy'] for x in valid)),
                shared_biosamples_wxs_wgs=len(samples('WXS') & samples('WGS')),
                rna_samples=len(samples('RNA-Seq')), layouts=sorted({x['library_layout'] for x in valid}),
                bytes_listed=sum(int(n) for x in valid for n in x['fastq_bytes'].split(';')))


if __name__ == '__main__':
    projects = ['PRJNA924786','PRJNA1212513','PRJNA489865']
    report = {'limits':'ENA file metadata only. Neither patient counts nor assay validation. No reads retrieved.'}
    with ThreadPoolExecutor(3) as pool:
        jobs = {p:pool.submit(inspect,p) for p in projects}
        for p,job in jobs.items():
            try:
                report[p] = job.result()
            except (requests.RequestException, ValueError) as error:
                print(p, str(error)[:130], flush=True)
                raise
    out = Path(__file__).resolve().parents[1]/'output/trackA_ena_technical_2026-12-26.json'
    out.write_text(json.dumps(report, indent=2)+'\n')
    for p in projects:
        print(p,{k:v for k,v in json.loads(out.read_text())[p].items() if k!='source'})
