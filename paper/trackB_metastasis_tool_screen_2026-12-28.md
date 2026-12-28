# Metastasis outlining tool and non-Yale check data (2026-12-28)

Public pages and papers only. No images, tables or weights were downloaded. No accuracy was measured by this project.

## Tool: AURORA (first choice)
- `brainles-aurora` 0.2.7 (https://pypi.org/project/brainles-aurora/). License shown as Apache 2.0 on the badge; the metadata also names AGPL v3, so check before use.
- Trained on 239 patients from two centers, tested on 94 from four others; median Dice 0.96 with T1 contrast alone (medRxiv 10.1101/2023.05.02.23289342). The listed centers and authors are not from Yale; the center list was not checked line by line.
- Weak point: trained on scans before surgery. Yale is mostly follow-up after treatment, so small and treated lesions are the risk. The page asks for a GPU with at least 6 GB.
- Avoid as "independent" tools: BraTS-METS models. Their training data includes Yale (arXiv 2609.24769).

## Check data
| Set | What it has | Yale overlap | Access | Weak point |
|---|---|---|---|---|
| Spanish set (OpenBTAI, PMC10104872) | 75 patients, 637 studies, 593 outlined scans, dates, treatments, volumes table | None expected: listed ethics approvals are from Spanish centers | Figshare, per the paper; license and size not confirmed | Small; outlines are semi-automatic, then corrected |
| UCSF-BMSR (https://registry.opendata.aws/ucsf-bmsr) | 560 MRIs, 412 patients, 5,136 outlined metastases | None expected: UCSF | Controlled access; non-commercial, no redistribution | Mostly one scan per patient; enhancing part only; no T2 |

## Proposed use (not locked)
1. Lock a volume-error limit first. The glioma limits were median 0.20 and mean 0.50 in log volume (`paper/trackB_vig_cfb_waw_protocol_2026-11-15.md`). Score small lesions and post-treatment scans separately.
2. The Spanish set has treatment records and a ready volumes table, so it can also be a small first trial of forecasting on metastases without Yale. Lock those rules before opening its tables.

Status: tool found, NOT validated. This gate is open, not passed.
