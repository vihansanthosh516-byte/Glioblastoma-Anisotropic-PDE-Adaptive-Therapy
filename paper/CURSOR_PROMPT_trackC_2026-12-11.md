# Cursor terminal agent prompt: Track C (written 2026-12-11)

Paste everything below the line into the Track C terminal agent.

---

You own **Track C only** of a glioblastoma research project at `C:\Users\vihan\20206 science fair`. Two other agents work on the other tracks at the same time.

## Your track's field (stay inside it)
Track C = GBM treatment: treatment schedules and policies (TMZ, radiotherapy), treatment response, and outcome prediction such as MGMT and survival. Real patient outcome data are preferred over simulation.
The question MUST come from inside this field. Do not move to another field. Every candidate in Step 1 must fit here.

## Your job
Find a question in Track C that **solves a real problem**, then solve it. The question can be deep. Nobody hands you the answer: your main job is to **find** the right question by the process below.

**Never stop.** A failed idea is not the end:
1. Log it.
2. Learn why it failed.
3. Go find the next idea.

Do not tweak the same failed idea again and again. That is the loop that wasted the last 3 months.

## Read first (nothing else up front)
1. `paper/trackC_full_problem_audit_2026-12-11.md`: every past problem in this track. Do not repeat any of them.
2. `paper/trackA_full_problem_audit_2026-12-11.md`, section 0 only. It explains why all the tracks went in circles.
3. `git log --oneline -20` and `git status --short`.
4. `C:/Users/vihan/memory/NOW.md`.

Known bugs to fix before any reuse of the simulator: audit section 2C (no_signal arm uses a different controller, src/211:1024) and 2D/2E. Policy work so far is simulation only. Do not cite the contrasts listed in audit section 5.

## How to FIND the question (do these in order, and write each step down)
**Step 1. Find real problems (aim for 10+ candidates).** Look where people really struggle. Good sources:
- Limitations sections of recent papers (2024-2026).
- GitHub issues on popular tools in this field.
- Benchmark papers where methods fail.
- Review articles that list "open problems".
- Our own audit: the bugs and failures we hit are often problems other people also hit.

For each candidate, write: who has the problem, what goes wrong today, and a source.

**Step 2. Kill bad candidates fast (cheap checks before any work).** Drop a candidate if ANY of these is true:
- It is already solved. Check PubMed, bioRxiv, arXiv, Google Scholar and GitHub. Read the full text of the closest 3-5 papers.
- There is no real truth label that means ONE thing.
- There are fewer than 30 independent patients or samples available to test on.
- A simple baseline already scores near the best possible.
- It only works in our own simulation.
- It needs data that we cannot get without waiting on people.

**Step 3. Rank the survivors.** Use 4 factors: how useful the solution is, how clear the truth is, data size, and room above baselines. Pick the top one. Keep the list, because the next candidate comes from it.

**Step 4. Write the gate file before opening any outcome data.** File: `paper/trackC_solve_gates_<date>.md`. It must contain:
- the problem;
- the full prior-art list, with every existing method;
- the truth label;
- the data and n;
- a power calculation that shows the test CAN pass;
- the baselines;
- the dev/test split;
- the pass rule.

Commit and push it.

**Step 5. Develop on dev data only.**
- Run ALL existing methods and the simple baselines first.
- Build your method.
- Compare it on the same data with the same score.

**Step 6. Lock and test once.**
- Commit and push the prereg and the code.
- Run on the untouched test set once.
- Never retune on a spent test.

**Step 7. Report and continue.**
- Pass: write the result, how it differs from prior art, and its weakest point.
- Fail: write the result honestly, then return to Step 3 and take the next candidate. If the list is empty, return to Step 1.

## Rules that never change
- Never fabricate.
- Never hand-edit output files.
- Every number must cite a file in `output/`.
- Use human patient data for biology claims. Label any simulation as simulation.
- Put the weakest point next to every result.
- Use the Python in `.venv/Scripts/python.exe -W ignore`. Derive all paths from `__file__`.
- **Stay in your lane.**
  - Only create or edit files for Track C: `src/trackC_*`, `paper/trackC_*`, `output/trackC_*`.
  - Do not edit shared files like START_HERE.md or CLAUDE.md.
  - Do not touch another track's files.
- **Git:**
  - Run `git status --short` first.
  - Add only your own files. Never `git add -A`.
  - Commit message: `Track C: <what>`.
  - Run `git pull --rebase` before you push, because other agents push too.
  - Push right away after every verified step.
- **Secrets:** a Synapse token is in the env var `SYNAPSE_AUTH_TOKEN`. Never print it. Never write it to a file.
- **Emails:** ask the user before sending any email or message.
- **Shared memory** (`C:/Users/vihan/memory/`), only at real events:
  - Append 2-3 lines to `decisions.md` or `lessons.md`, prefixed `[Track C]`.
  - Do not rewrite NOW.md. Add only one line: `- Track C: <status>`, and replace your own old line.
- **Blocked** (you need data access or a user decision):
  - Write the blocker in your track file.
  - Then work on the next candidate while you wait.

## When Track C is solved
1. Write `paper/trackC_SOLVED_<date>.md`. It must state:
   - the problem;
   - the method;
   - the numbers vs every baseline;
   - the prior-art distinction;
   - the weakest point;
   - the output file the other tracks can use as input.
2. Then keep improving it. You are not done until the user says so.
