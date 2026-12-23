# Track C: prior-art review of the branch-trained scan policy (2026-12-22)

**Verdict: the training method is NOT new. Do not claim a new method.** The exact GBM/temozolomide combination was not found, but
that is a new application at most, and this search cannot prove it.

## Each part of our method and who did it first
| Our part | Closest prior work | Match |
|---|---|---|
| Try an action from a state, follow the current policy to the end, regress the outcome, choose the best predicted action | Ross and Bagnell 2014, AggreVaTe and NRPI ([arXiv 1406.5979](https://arxiv.org/abs/1406.5979)). Includes a version with an outcome for ALL actions and argmax regression | Same core idea |
| Works from partial observations | Same paper: a footnote says the derivations carry over to features in partially observed problems | Same |
| One model per stage, learned last to first | Policy Search by Dynamic Programming, Bagnell et al. 2003 (described in arXiv 1406.5979 and [1306.0539](https://arxiv.org/abs/1306.0539)); backward Q-learning for treatment regimes ([PMC4596799](https://pmc.ncbi.nlm.nih.gov/articles/PMC4596799/)) | Same |
| Same random noise for every action | PEGASUS, Ng and Jordan 2000 ([arXiv 1301.3878](https://arxiv.org/abs/1301.3878)); common random numbers with rollouts ([arXiv 2605.04732](https://arxiv.org/abs/2605.04732)) | Same principle |
| Boosted trees as the regressor | Gradient-boosted fitted Q-learning (cited in the review [PMID 39999597](https://pubmed.ncbi.nlm.nih.gov/39999597/)); [arXiv 2006.05595](https://arxiv.org/abs/2006.05595) | Known choice |

## Closest cancer papers
| Paper | What it already has | What differs from ours |
|---|---|---|
| Xie et al., Oct 2026 ([arXiv 2610.22336](https://arxiv.org/abs/2610.22336)) | Hidden patient parameters, history-based policy, biomarker error, shifts in dynamics, broad simulated population, same random numbers in testing | Prostate cancer; PPO-type training; one progression rule |
| Gallagher et al. 2024 ([PMC11148552](https://pmc.ncbi.nlm.nih.gov/articles/PMC11148552/)) | Deep learning policy from tumor size at visits, sensitive and resistant cells, training on many virtual patients, reward for treatment breaks | Prostate cancer; A3C training |
| Single-threshold partial-cycle therapy ([PMC13336478](https://pmc.ncbi.nlm.nih.gov/articles/PMC13336478/)) | At each visit the policy chooses HOW LONG to treat before the next visit; PPO with memory; reward saves drug | Prostate cancer; 7 fitted patients |
| de Saporta et al. ([arXiv 2401.03972](https://arxiv.org/abs/2401.03972)) | Noisy marker, hidden state, treatment and visit choice by Monte Carlo planning, treatment cost | Myeloma; online planning |
| Alamir ([arXiv 1905.04937](https://arxiv.org/abs/1905.04937)) | Feedback policy by regression and value iteration with 12 uncertain parameters | Not GBM; no scan-history policy found in the passages read |
| Houy and Le Grand 2018 ([PMC6019254](https://pmc.ncbi.nlm.nih.gov/articles/PMC6019254/)) | Temozolomide, varied patients, Monte Carlo tree search | One schedule for the population; toxicity limit; no resistant cells found in the passages read |
| Zade et al. 2020 ([PMID 32311510](https://pubmed.ncbi.nlm.nih.gov/32311510/)) | Q-learning for temozolomide in simulated GBM | Abstract only |

## What was not found
No paper found combines GBM, temozolomide courses, noisy scans, a baseline and a RANO-like endpoint, a cost per course, and tests
against schedules chosen inside each test world. This is a combination of known parts.

## How the search was done, and what is unverified
- Searches of a paper index (PubMed, bioRxiv, arXiv) from about 10 angles, and one web search. The citation search returned nothing.
- Method passages were read for 1406.5979, 2610.22336, PMC11148552, PMC13336478, 2401.03972, 1905.04937, 2605.04732 and PMC6019254.
  They were not read from start to end. The other papers were read as abstracts, or as they are described in the papers above.
- Not opened: Bagnell et al. 2003, Houy and Le Grand 2019 (personalized temozolomide, PMID 31606107), full text of Zade et al. 2020.
- A finite search cannot prove that something is new. It can prove that something is not new, and here it did for the method core.

## What we may say
- Allowed: "In simulation, a known type of rollout-trained policy, applied to GBM temozolomide scans, beat the best fixed schedule and the
  best scan rule in 7 of 7 test worlds, with an assumed cost of 5 days per course."
- Not allowed: "new method", "first", "better than all methods", or any patient benefit.
