"""Logical test of exon-only observability. No claims about actual GLASS capture."""
import gzip
import json
import sys
from pathlib import Path
from hashlib import sha256

path = Path(sys.argv[1])
assert sha256(path.read_bytes()).hexdigest() == '81359865bab048361cbeaf91c9441aac4c700b63978e6691d579d78bf2322d30'
observed = set()
with gzip.open(path, 'rt') as gtf:
    for line in gtf:
        if 'gene_id "ENSG00000147889.' not in line:
            continue
        fields = line.split('\t')
        if fields[0] != 'chr9':
            continue
        span = range(int(fields[3]), int(fields[4])+1)
        if fields[2] == 'gene':
            gene = set(span)
        elif fields[2] == 'exon':
            observed.update(span)
assert observed and observed < gene
missing = gene - observed
gap = max((list(range(i, next((j for j in range(i,max(gene)+2) if j not in missing))))
           for i in missing if i-1 not in missing), key=len)
# Construct a hypothetical retained interval within the unobserved region.
retained = set(gap)
assert not observed.intersection(retained) and gene.intersection(retained)
report = dict(reference='GENCODE v36 chr9 ENSG00000147889', span_bp=len(gene),
              exon_union_bp=len(observed), unobserved_bp=len(missing),
              largest_gap_bp=len(gap), same_exon_observations=True, same_whole_gene_state=False,
              limits='Hypothetical exon-only readout. Actual kits, off-target reads and segmentation can differ. No error rate inferred.')
out = Path(__file__).resolve().parents[1]/'output/trackA_exon_observability_2026-12-28.json'
out.write_text(json.dumps(report, indent=2)+'\n')
print(json.loads(out.read_text()))
