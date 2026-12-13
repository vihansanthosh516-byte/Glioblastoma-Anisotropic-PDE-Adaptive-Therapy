"""Additional public bibliographic queries specific to state templates. No assay data."""
from pathlib import Path
import trackA_finish_search as base

base.OUT = Path(__file__).resolve().parents[1] / 'output' / 'trackA_finish_template_search.json'
base.Q = {
    'PubMed': [
        '(CDKN2A[tiab] OR "9p21"[tiab] OR "p16INK4A"[tiab]) AND ("partial deletion"[tiab] OR "intragenic deletion"[tiab] OR "partial loss"[tiab] OR "exon deletion"[tiab] OR "whole-gene deletion"[tiab]) AND (cancer[tiab] OR glioma[tiab] OR glioblastoma[tiab] OR tumor*[tiab])',
        '(CDKN2A[tiab] OR "9p21"[tiab]) AND (CDKN2B[tiab] OR MTAP[tiab] OR "CDKN2B-AS1"[tiab]) AND (predict*[tiab] OR infer*[tiab] OR classif*[tiab]) AND (RNA[tiab] OR "gene expression"[tiab] OR transcriptom*[tiab]) AND (deletion*[tiab] OR "copy number"[tiab])',
        '("copy number"[tiab] OR "copy-number"[tiab]) AND (transcriptom*[tiab] OR "gene expression"[tiab]) AND ("mixture model*"[tiab] OR "hidden markov"[tiab] OR "state space"[tiab] OR "latent state*"[tiab] OR "mixture of expert*"[tiab]) AND (joint[tiab] OR infer*[tiab] OR integrat*[tiab]) AND (cancer[tiab] OR tumor*[tiab])',
        '("copy number"[tiab] OR "somatic alteration*"[tiab]) AND (transcriptom*[tiab] OR "gene expression"[tiab] OR "RNA-seq"[tiab]) AND ("multitask"[tiab] OR "multi-task"[tiab] OR "multi-label"[tiab] OR "privileged information"[tiab] OR "label powerset"[tiab] OR "structured output"[tiab] OR "multi-output"[tiab]) AND (predict*[tiab] OR infer*[tiab])',
        '("gene expression"[tiab] OR transcriptom*[tiab] OR mRNA[tiab]) AND ("predicting copy number"[tiab] OR "predict copy number"[tiab] OR "inferring copy number"[tiab] OR "infer copy number"[tiab] OR "predicting DNA copy"[tiab] OR "predict DNA copy"[tiab]) AND (cancer[tiab] OR tumor*[tiab] OR chromosom*[tiab])',
        '("copy number alteration*"[tiab] OR "copy number variation*"[tiab]) AND ("template matching"[tiab] OR "nearest centroid"[tiab] OR "nearest neighbor"[tiab] OR "state template*"[tiab] OR "nearest neighbour"[tiab]) AND ("gene expression"[tiab] OR transcriptom*[tiab] OR "RNA-seq"[tiab])',
    ],
    'EuropePMC': [
        'TITLE_ABS:(CDKN2A AND ("partial deletion" OR "intragenic deletion" OR "partial homozygous deletion" OR "complete deletion") AND (glioma OR glioblastoma OR "copy number"))',
        'TITLE_ABS:(("copy number" OR "DNA dosage") AND ("label powerset" OR "privileged information" OR "multi-label" OR "multitask learning" OR "multi-task learning" OR "structured prediction") AND ("gene expression" OR "RNA-seq" OR transcriptomic))',
        'TITLE_ABS:(("copy number" OR "homozygous deletion") AND ("predict from expression" OR "predicting from gene expression" OR "predicting copy number" OR "predict DNA copy number" OR "inference from gene expression" OR "inference from bulk RNA" OR "predict copy number alterations" OR "infer DNA copy number"))',
        'TITLE_ABS:((CDKN2A OR MTAP) AND ("copy number" OR "deep deletion") AND ("RNA sequencing" OR "gene expression") AND (classifier OR "machine learning" OR "predict deletion" OR "predicting deletion"))',
    ],
    'OpenAlex': [
        '"infer copy number" "gene expression" glioma classifier',
        'CDKN2A "partial deletion" MTAP "RNA" glioblastoma',
        '"copy number" "gene expression" "mixture model" "hidden Markov" cancer infer DNA',
    ],
    'GitHub': ['"CDKN2A" "copy number" RNA in:readme language:Python', 'CNAPE "copy number" in:readme', '"infer copy number" "bulk" gene expression in:readme'],
    'SemanticScholar': ['"gene expression" + "copy number" + "mixture model" + cancer', '"CDKN2A" + "partial deletion" + glioma'],
}
if __name__=='__main__':
    base.main()
