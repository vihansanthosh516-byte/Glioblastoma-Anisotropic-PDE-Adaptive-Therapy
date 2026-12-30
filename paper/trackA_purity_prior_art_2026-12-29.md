# Track A | Purity-aware RNA triage | 2026-12-29

**Partly new.** The target, bulk RNA copy-number inference, and removal of nonmalignant RNA contributions all have precedents. The narrower question is whether marker-estimated background at CDKN2A improves referral for same-tumour DNA confirmation of whole-gene zero copies in primary GBM. I could not verify that exact combination. This is an evidence gap, not proof of first use.

The [transfer failure](trackA_tcga_transfer_result_2026-12-29.md) and [miss review](trackA_tcga_miss_diagnosis_2026-12-30.md) motivated this hypothesis after outcomes were known. Batch effects could explain the association. A high immune signal does not establish which cells supplied the transcript. Even accurate cell fractions need not equal RNA fractions, and transcriptional suppression can mimic a deletion.

## Search and limits

Searched PubMed/PMC, bioRxiv, medRxiv, arXiv, GitHub and Google Patents across cancers. Combined bulk RNA, RNA-seq, transcriptome and expression with CNA, CNV, gene dosage, homozygous/deep deletion, CDKN2A, p16, purity, stromal, contamination, deconvolution, admixture, allele loss and clonality. Followed named tools to the methods or technical documents linked below. Included adjacent work when it addressed a specific component. No closer verified medRxiv or arXiv method emerged. Indexing, inaccessible supplements and undocumented code paths limit negative findings. No code was run, no independent outside review obtained, and no patent clearance assessed.

## Closest precedents

| Source and evidence | What the method does | Difference and weakest point |
|---|---|---|
| [CNAPE](https://pubmed.ncbi.nlm.nih.gov/31581092/) · [methods](https://www.biorxiv.org/content/10.1101/704486v1.full.pdf) · [code](https://github.com/WangLabHKUST/CNAPE) | Multinomial LASSO uses locus, neighbouring and interacting gene expression to infer copy states. Glioma CDKN2A deep deletion is direct prior art. | No explicit marker-derived normal CDKN2A contribution identified. Predictors might capture it implicitly. Deep deletion labels need not mean complete whole-gene loss. |
| [HLA allele-specific expression loss](https://pmc.ncbi.nlm.nih.gov/articles/PMC9912643/) · assessment of HLA-I ASE loss | Combines arcasHLA-quant RNA allele fractions with tumour purity and ploidy from paired DNA analyses to estimate tumour allele expression after accounting for normal admixture. | Strong precedent for correcting residual RNA at a locus. Requires information unavailable before DNA and targets allelic expression loss. Could not verify an RNA-only DNA deletion mode. |
| [CaSpER](https://pmc.ncbi.nlm.nih.gov/articles/PMC6941987/) · [code](https://github.com/akdess/CaSpER) | Multiscale smoothing and hidden Markov segmentation integrate expression with B-allele frequency shifts. The allele-shift derivation considers impurity. | Does not establish sample-specific marker prediction of background transcripts. Focal boundary resolution at this locus unverified. |
| [SuperFreq](https://academic.oup.com/bioinformatics/article/37/22/4023/6300509) · RNA workflow | Uses reference-normalized counts, allelic imbalance and uncertainty to infer segment copy states and clonality. | Clonality accounts for dilution through segment evidence. Could not verify a cell-type-specific CDKN2A background or performance on short deletions. |
| [RCANE](https://www.nature.com/articles/s42003-025-08712-6) · [code](https://github.com/HowardGech/RCANE) | Learns genome-wide somatic copy-number intensities from filtered bulk TPM using graph attention and DNA array supervision. | No explicit nonmalignant locus contribution verified. Learned features could encode purity. Continuous intensity does not establish whole-gene zero status. |
| [RNAseqCNV](https://pmc.ncbi.nlm.nih.gov/articles/PMC9177690/) · [code](https://github.com/honzee/RNAseqCNV) | Combines variance-stabilized counts and minor allele fractions in sequential random forests for chromosome-arm changes. Ambiguous low-purity training calls are a limitation. | Arm-level inference cannot establish focal loss. No validated GBM locus mode verified. |
| [CNVkit RNA workflow](https://cnvkit.readthedocs.io/en/stable/rna.html) | Corrects gene expression biases and weights genes using copy-number/expression correlation for segmentation. | Downstream purity adjustment differs from estimating which transcripts originated in normal cells. No marker-based locus correction verified in this workflow. |
| [DeMixT](https://wwylab.github.io/DeMixT/) · algorithm and package | Estimates mixture proportions and component-specific gene expression using reference information and iterative conditional modes. | A close background-estimation precedent. Could not verify use as a whole-gene deletion classifier. Reference transfer to GBM remains uncertain. |
| [WO2020081012A1](https://patents.google.com/patent/WO2020081012A1/en) · specification | Describes purity-weighted malignant and stromal expression contributions and discusses ASCAT and ESTIMATE. | The mixture principle is disclosed. No exact CDKN2A referral application verified. Claim scope and related patent families remain unresolved. |

## What remains to establish

A future comparison would have to separate general purity adjustment from locus-specific background estimation and include the frozen rule, simple locus and trio scores, genome-wide regularization, CNAPE, RCANE and applicable segment callers under the same referral conditions. Allelic methods require reads or allele counts. Single-cell tools such as [CopyKAT](https://github.com/navinlabcode/copykat) cannot be assumed interchangeable with bulk inputs. No superiority, clinical utility or independent replication is established here.

**Verdict — partly new.**
