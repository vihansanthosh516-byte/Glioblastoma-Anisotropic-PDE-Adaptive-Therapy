# The math, checked again step by step (2026-12-31)

**Short answer: the six theorems hold in this second look. One sentence around theorem 2 was too strong and is corrected.** The checker is the same AI assistant (Claude) that wrote the proofs. **No mathematician has checked them.**

Each proof was read again line by line, and the steps were recalculated by new code (`src/rowfix_math_check.py`, which does not use the first code). All 14 checks hold: `output/rowfix_math_check_2026-12-31.json`.

| Theorem | Steps recalculated | Found |
|---|---|---|
| 1, enough rows | eigenvalues at most 4; determinant step; better bound for shifts; exact chance for one wrong place in 3 cases | holds |
| 2, too few rows | information of a row by integration; error against the limit | theorem holds. The text said that 2 ln(M) / I rows are "always enough". At that number the bound is only 1/2. With 6 / I rows more it is 2.5%. Corrected in `rowfix_math_2026-12-28.md` |
| 3, no order | count of near orders by listing all 5,040 orders of 7 names; the 18% example | holds |
| 4, price of a slip | formula against 4 million random draws | holds |
| 5, dependent noise | formula against simulation, largest difference 0.0024 | holds |
| 6, whole path | one wrong segment; all 2,187 paths of a small case listed | holds |

## What nobody outside has checked
- All six proofs. Numbers can find a mistake, but they cannot prove a theorem.
- The step in theorem 6 that replaces one wrong segment by the true path. We read it again and it is a known kind of argument, but this is the step a mathematician should look at first.
- Whether the theorems are new. We say they are not (see the two notes).

## What the math does not say
- It covers the usual level only. rowfix also uses spread, partner genes, several tables at once and a choice between answers. **There is no theorem about the whole tool.**
- Theorems 1 to 4 need independent rows, and real tables break this. Theorems 5 and 6 need normal noise.
- The math explains why refusing is needed. That rowfix works comes from the tests, not from the math.
