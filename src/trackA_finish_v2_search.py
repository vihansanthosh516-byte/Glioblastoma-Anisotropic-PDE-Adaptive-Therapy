"""Search for rival verification policies and public cohorts. Metadata and bibliographic records only."""
from pathlib import Path
import trackA_finish_search as base

base.OUT=Path(__file__).resolve().parents[1]/'output'/'trackA_finish_v2_search.json'
base.Q={
    "PubMed":[
        '("calibration slope"[tiab] OR "calibration-in-the-large"[tiab] OR "calibration intercept"[tiab]) AND ("verification bias"[tiab] OR missing outcome*[tiab] OR "two-phase sampling"[tiab] OR "optimal sampling"[tiab] OR "partial verification"[tiab] OR "outcome-dependent"[tiab] OR "selective labeling"[tiab] OR "class imbalance"[tiab] OR "selective labels"[tiab])',
        '(("risk score"[tiab] OR "prediction model"[tiab] OR "clinical model"[tiab]) AND (recalibrat*[tiab] OR "model updating"[tiab] OR "model validation"[tiab])) AND ("optimal design"[tiab] OR "validation sampling"[tiab] OR "risk-based sampling"[tiab] OR "two-phase"[tiab] OR "predictive case-control"[tiab])',
        '("logistic regression"[tiab] OR "binary outcome"[tiab]) AND ("optimal sampling"[tiab] OR "outcome ascertainment"[tiab] OR "two phase sampling"[tiab] OR "missing outcomes"[tiab]) AND (verif*[tiab] OR calibrat*[tiab] OR "validation studies"[tiab] OR "optimal allocation"[tiab])',
        '("partial identification"[tiab] OR "sharp bound*"[tiab] OR "selective verification"[tiab] OR "partial verification"[tiab]) AND ("diagnostic accuracy"[tiab] OR predict*[tiab] OR "model evaluation"[tiab]) AND (calibrat*[tiab] OR "logistic"[tiab] OR "ROC"[tiab] OR "verification"[tiab])',
        '("active testing"[tiab] OR "active search"[tiab] OR "adaptive verification"[tiab] OR "active evaluation"[tiab]) AND ("model evaluation"[tiab] OR "model validation"[tiab] OR "calibration"[tiab] OR "unlabeled data"[tiab] OR "risk estimation"[tiab])',
        '(glioblastoma[tiab] OR "diffuse glioma"[tiab]) AND ("multi-omic*"[tiab] OR "multiomic*"[tiab] OR "matched DNA"[tiab] OR "integrated genom*"[tiab] OR "whole-exome"[tiab] OR "whole-genome"[tiab] OR "exome sequencing"[tiab]) AND (RNA[tiab] OR "RNA-seq"[tiab] OR transcriptom*[tiab] OR "bulk expression"[tiab]) AND (biops*[tiab] OR primary[tiab] OR resect*[tiab] OR "newly diagnosed"[tiab] OR "treatment-naive"[tiab] OR "patient-derived"[tiab])',
        '(glioblastoma[tiab] OR "high-grade glioma"[tiab]) AND ("copy number"[tiab] OR "somatic alteration*"[tiab] OR allelic[tiab]) AND ("bulk RNA"[tiab] OR transcriptom*[tiab] OR "RNA sequencing"[tiab] OR "RNA-seq"[tiab]) AND (2024:2026[dp])',
        '(CDKN2A[tiab] OR INK4A[tiab] OR 9p21[tiab]) AND (glioblastoma[tiab] OR glioma[tiab]) AND ("complete loss"[tiab] OR "complete deletion"[tiab] OR "partial deletion"[tiab] OR "intragenic"[tiab] OR discordance[tiab] OR "zero copies"[tiab] OR "whole gene"[tiab] OR "exon 1"[tiab] OR "reflex test*"[tiab])',
    ],
    "EuropePMC":[
        'TITLE_ABS:(("calibration slope" OR "calibration intercept") AND ("partial identification" OR "selective verification" OR "missing outcomes" OR "optimal sampling" OR "two-phase sampling" OR "selective labels" OR "verification bias" OR "active testing"))',
        'TITLE_ABS:(("logistic calibration" OR "recalibration" OR "logistic regression") AND ("imperfect population identifier" OR "predictive case-control" OR "model modification learning" OR "budgeted sampling" OR "optimal validation sampling" OR "active model evaluation"))',
        'TITLE_ABS:(("selective verification" OR "verification bias" OR "partial identification") AND ("risk model" OR "binary outcome" OR calibration OR "model evaluation"))',
        'TITLE_ABS:((glioblastoma OR "diffuse glioma") AND ("purity and ploidy" OR "absolute copy number" OR "allele-specific copy number" OR WGS OR WES OR "whole exome") AND (transcriptome OR "RNA sequencing" OR "RNA-seq" OR "bulk RNA")) AND FIRST_PDATE:[2022-01-01 TO 2026-12-14]',
    ],
    "OpenAlex":[
        '"calibration slope" "verification bias" outcome missing risk model prediction',
        '"predictive case-control" "recalibration" optimal sampling risk scores',
        '"partial identification" "calibration" "selective labels" prediction binary',
        '"logistic regression" "selective verification" "calibration" partial outcomes',
    ],
    "SemanticScholar":[
        '"calibration slope" + ("verification bias" | "two phase sampling" | "optimal sampling" | "selective verification")',
        '"partial identification" + ("selective labels" | "selective verification")',
        '"active testing" + ("calibration" | "label budget") + ("evaluation" | "risk estimation")',
        '"robust test cover" | "fault-tolerant test cover" | "fault tolerant test collection" | "multiple test cover"',
    ],
    "arXiv":[
        'all:"selective verification" OR all:"selective labels" AND all:"partial identification"',
        'all:"calibration slope" AND (all:"verification" OR all:"active" OR all:"semi-supervised" OR all:"partial identification")',
        'all:"calibration" AND (all:"active model evaluation" OR all:"predictive case control" OR all:"active risk estimation")',
    ],
    "GitHub":[
        '"calibration slope" "verification bias" in:readme',
        '"partial identification" "selective labels" in:readme',
        '"predictive case control" in:readme',
        '"selective verification" bounds in:readme',
    ],
}
if __name__=="__main__":
    base.main()
