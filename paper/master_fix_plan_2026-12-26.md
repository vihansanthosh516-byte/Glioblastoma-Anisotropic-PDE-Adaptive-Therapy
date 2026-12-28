# Master fix plan, Tracks B and C (claude), 2026-12-26

Scope: what to fix and add next. Track A belongs to Codex. Integration belongs to the user's other chat; this file only lists what to hand over.
Rules kept: no retuning on spent tests, locked rules pushed before every run, failures recorded, subagents on model haiku.

## Track C (status: locked test 236 PASS, simulation)

| # | Item | Why | Who | Size |
|---|---|---|---|---|
| C1 | Train a cost-aware controller (cost as an input, 0 to 10 d) | Win fails at 10 d vs gallagher | me, CPU local | 1-2 days |
| C2 | Locked test of C1 on new worlds (new5/new6, about 150) with the rule at 2, 5 and 10 d | A new version needs a new test | me | 8 h run |
| C3 | Second world family (different drift and noise law) | Every win is in one assumed family | swarm: 3 haiku agents draft families, I pick 1 and lock it | 1 day |
| C4 | Ask authors for original code (gallagher, Zade, Houy) and compare to our rebuilds | Rivals are our rebuilds | user sends emails; haiku agent drafts them | waits on replies |
| C5 | Independent recompute of 236 from the saved parts | Outside check of the numbers | 1 haiku agent, read-only | 1 h |
| C6 | Fix the old registry problem (`timing.json` text 20262094) | Registry check is not clean | me | 30 min |
| C7 | Effect size in context: lead as % of mean score, per world plot | Leads of about 1 d look small | 1 haiku agent writes the figure script | 2 h |
| C8 | Full prior-art search for controllers like T5v3 | Uniqueness rule | swarm: 4 haiku research agents (PubMed, arXiv, Google Scholar, patents), I merge | half day |

## Track B — CORRECTED 2026-12-28: B1-B3 were already done 2026-11-17 to 11-19. The locked VIG test on CFB + WAW FAILED (`paper/trackB_vig_cfb_waw_result_2026-11-19.md`). Rows B1-B3 below are out of date.

| # | Item | Why | Who | Size |
|---|---|---|---|---|
| B1 | Check Kaggle kernel `trackb-ptglioma-nnunet-train`; resume until `checkpoint_final.pth` | Step 3 of the lock chain is unfinished | me | 1-3 Kaggle sessions |
| B2 | Gate G1 on UCSD (needs user OK for the upload) | Next step of the locked protocol | user approves, then me | 1 day |
| B3 | Gate G2 on CFB t0, then steps 4-7 of the protocol | Only open path to a Track B pass | me | days |
| B4 | Search for more untouched cohorts (need about 255 patients; have 186) | Power is about 0.56 | swarm: 5 haiku agents, one per source type (TCIA, Zenodo, OpenNeuro, Synapse, papers) | half day |
| B5 | Prior-art update for VIG after Lindner & Fiehler 2026 | Novelty is narrow | 2 haiku research agents | 2 h |

## Hand-over to Integration (user's other chat, do not edit here)
- Track C result: `paper/trackc_writeup_2026-12-26.md` (579933c).
- Track B: no pass yet. Status is in `START_HERE.md`.
- No patient-level join exists between A, B and C. Show them side by side; do not merge the data.

## Order (my recommendation)
1. C5, C6, B1 (quick, start now, run in parallel).
2. C8 and B4 swarms (parallel, read-only).
3. C1 then C2 (long CPU job; B1 runs on Kaggle at the same time).
4. B2/B3 after the user approves the UCSD upload.
5. C3, C4, C7, B5 as time allows.

## Needs the user
- OK to upload UCSD images to the private Kaggle dataset (B2).
- Send the author emails yourself (C4).
