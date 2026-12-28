"""Reference annotation comparison only. No GLASS assay or prediction inputs."""
import csv
import gzip
import hashlib
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REL = ROOT / "output/trackA_a23_release"
OLD = "770f48d9aecd9bdecdf147fd141c23670b215bccbdbfa459048f45b02581c2ed"


def extract(path, wanted, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError("Unexpected annotation")
    names = defaultdict(set)
    exons = defaultdict(set)
    transcripts = defaultdict(set)
    with gzip.open(path, "rt", encoding="utf8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip().split("\t")
            if parts[2] != "exon":
                continue
            attrs = parts[8]
            gene = attrs.split('"', 2)[1].split('.')[0]
            if gene not in wanted:
                continue
            if not attrs.startswith('gene_id "'):
                raise ValueError("Unexpected attribute order")
            name = re.search(r'gene_name "([^"]+)"', attrs)
            if name:
                names[gene].add(name[1])
            exons[gene].add((parts[0],int(parts[3]),int(parts[4])))
            transcripts[gene].add(re.search(r'transcript_id "([^".]+)', attrs)[1])
    def length(regions):
        total, end, chrom = 0, 0, None
        for ref, start, stop in sorted(regions):
            if ref != chrom:
                chrom, end = ref, 0
            total += max(0, stop-max(end,start-1))
            end = max(end,stop)
        return total
    return {g:dict(names=sorted(names[g]), exon_union_bp=length(exons[g]),
                   transcript_count=len(transcripts[g])) for g in sorted(wanted)}


ref = json.loads((REL/'additional.json').read_text())['reference']
primary = {ref['ids'][i] for i in [*range(9), *ref['left'], *ref['right']]}
wanted = set(ref['ids'])
with (REL/'genes.tsv').open() as f:
    symbols = {r['gene_id']:r['gene_name'] for r in csv.DictReader(f, delimiter='\t')}
old = extract(Path(sys.argv[1]), wanted, OLD)
NEW = "81359865bab048361cbeaf91c9441aac4c700b63978e6691d579d78bf2322d30"
new = extract(Path(sys.argv[2]), wanted, NEW)
if not all(symbols[g] in new[g]['names'] for g in primary):
    raise ValueError('Check scorer annotation')
diff = {g:dict(scorer_name=symbols[g], ensembl75=old[g], gencode36=new[g]) for g in sorted(primary)}
summary = dict(features=len(primary),
               missing=[symbols[g] for g in sorted(primary) if not old[g]['exon_union_bp']],
               renamed={symbols[g]:old[g]['names'] for g in sorted(primary) if symbols[g] not in old[g]['names']},
               changed_exon_lengths=sum(old[g]['exon_union_bp']!=new[g]['exon_union_bp'] for g in primary),
               changed_transcript_counts=sum(old[g]['transcript_count']!=new[g]['transcript_count'] for g in primary))
report = dict(summary=summary,sha256=[OLD,NEW],features=diff,
              limit='Reference annotations only. Exon union is not kallisto effective length. No patient scores.')
out=ROOT/'output/trackA_annotation_bridge_2026-12-28.json'
out.write_text(json.dumps(report,indent=2)+'\n')
check=json.loads(out.read_text())
print(check['summary'], check['features']['ENSG00000147889'])
