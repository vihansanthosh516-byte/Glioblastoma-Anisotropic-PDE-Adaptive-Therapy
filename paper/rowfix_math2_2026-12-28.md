# When neighboring rows depend on each other: why the first proofs fail on real tables

**Short answer.** The first theorem (`rowfix_math_2026-12-28.md`) failed on real tables mostly because some stretches carry almost no information. In them the table and the reference hardly rise and fall together. For stretches of 100 rows or more, 95 of 100 errors were in the flattest quarter of the stretches. Two new bounds allow such stretches, dependent noise, and slips. Their weak point: they are loose, and the first one needs numbers that are only known when the true place is known.

Status: written by an AI assistant (Claude), checked by simulation, **not checked by a mathematician**. Practice tables only. This is not a locked test.

## Theorem 5: one stretch, any values, dependent noise
Let x_i = r y_{a(i)} + e_i for the L rows of a stretch. The names' levels y are fixed numbers and can depend on each other in any way. The noise e is jointly normal with mean m and covariance S. The finder takes the place with the smallest sum of (x_i - r y_{name})^2. For a wrong place b let d_i = r (y_{a(i)} - y_{b(i)}). Then

**P(wrong place) <= sum over b of Q( (|d|^2 + 2 d.m) / (2 sqrt(d'S d)) ),**

where Q is the upper tail of the standard normal.

*Proof.* Place b wins only if |e + d|^2 <= |e|^2, that is -2 d.e >= |d|^2. The number d.e is normal with mean d.m and variance d'S d. Add over all b. QED

What it says:
- If the largest eigenvalue of S is v and m = 0, each term is at most (1/2) exp(-|d|^2 / (8 v)). Dependent noise acts like stronger independent noise.
- If a stretch has its own slope t instead of r, then m = (t - r) y_a. As t goes to 0, d.m eats up |d|^2, and more rows do not help.

## Theorem 6: the whole path, with slips
The walk gives each path the score: minus the sum of (x_i - r y_{name})^2 / (2 v), minus k for each jump. Let the noise have mean 0, and let v be at least the largest eigenvalue of its covariance. For a set of rows in a row (a "segment"), let a wrong path differ from the true one in every row of the segment and agree just before and after it. Let J' and J be the numbers of jumps of the wrong and the true path there, with both borders. Then

**P(row i gets a wrong state) <= sum over all such segments that contain i of exp(-k (J' - J)/2 - |d|^2 / (8 v)).**

The sum over all segments is computed exactly by one forward and one backward pass, as in a hidden Markov model.

*Proof.* If the best path is wrong at row i, take the longest wrong segment around i. Putting the true path back in that segment gives another allowed path, so its score is not higher. The score difference there is -(|d|^2 + 2 d.e)/(2v) - k(J' - J) >= 0. By Chernoff with factor 1/2, its probability is at most exp(-k(J' - J)/2 - |d|^2/(4v)) E exp(-d.e/(2v)), and the last factor is at most exp(|d|^2/(8v)), because the variance of d.e is at most v |d|^2. Add over all segments. QED

## Check 1: simulated paths with slips
`output/rowfix_limits2_path_2026-12-28.json`: 600 rows, 200 states, 4 slips, 400 repeats, noise correlation between neighbors 0, 0.3 or 0.6, r = 0.8, 0.9, 0.95, two jump costs.

- In all 18 cases no row was above its bound (3 standard errors allowed).
- With jump cost 20, the real number of wrong rows was 1.7 to 14.4 of 600, and the bound was 9.4 to 542.6. So the bound is true but 5 to 41 times too high.
- With jump cost 12 the bound says nothing (600 of 600) in 6 of 9 cases.

## Check 2: why real tables break the first theorem
`output/rowfix_limits2_cause_2026-12-28.json`: 3 practice tables, 200 stretches per point, all name orders and shifts. The columns "own ..." put values into theorem 5 that were measured in each stretch **at its true place**. So they explain the errors. They do not predict them.

| Table | Rows | Real error | Bound, same noise everywhere | Bound, own offset | Bound, own slope and offset | Errors in the flattest quarter |
|---|---|---|---|---|---|---|
| GSE5281 | 100 | 3.5% | 0.8% | 7.9% | 36.9% | 7 of 7 |
| GSE5281 | 300 | 0.0% | 0.1% | 0.1% | 0.1% | none |
| GSE50161 | 100 | 19.0% | 1.2% | 5.6% | 40.8% | 33 of 38 |
| GSE50161 | 300 | 14.5% | 0.0% | 0.0% | 20.9% | 29 of 29 |
| GSE100935 | 100 | 12.0% | 0.0% | 1.0% | 35.6% | 24 of 24 |
| GSE100935 | 300 | 1.0% | 0.0% | 0.1% | 4.0% | 2 of 2 |

- "Same noise everywhere" is the old idea. It is broken in 5 of the 6 lines. A different noise size or a different offset for each stretch does not repair it in all tables.
- Only the bound with an own slope is above the real error in all 6 lines (and in the 3 lines for 50 rows, which are in the file). It is 2 to 11 times too high at 100 rows.
- In GSE50161 the flattest 5% of the stretches of 300 rows have a slope of about 0. This is why more rows did not help there.
- A finder that lets each stretch have its own line (correlation) is hardly better: 17.0% instead of 19.0% (GSE50161, 100 rows), 11.0% instead of 12.0% (GSE100935), but 4.5% instead of 3.5% (GSE5281). So a better formula on the usual level alone does not solve it.

## What it means for rowfix
- In flat stretches the usual level cannot give the place. A tool must use other clues (spread, partner genes), carry evidence over from the neighbors, or refuse. rowfix does all three. This supports its design but does not prove it is the best one.
- Noise that depends on neighbors makes a tool too sure if it counts rows as independent. This may be one reason why rowfix was too sure in test 3 (`rowfix_test3_result_2026-12-28.md`). **We did not test that.**
- Possible next step: weaken the evidence of each row by the size of the neighbor dependence. That would be a change of the tool and would need a new fair test on fresh tables.

## Is this math new?
No. Chernoff bounds, and adding over wrong segments of a path, are standard (the second is known from the theory of convolutional codes; we name this from memory and did not look it up). Matching of dependent sequences is also studied: databases with Markov rows (Bakirtas and Erkip, arXiv 2202.01730) and correlated time series (Araya and Tyagi, arXiv 2511.18553, abstract read). Say "a known kind of proof used for our problem".

## Limits
- Normal noise is assumed. Real noise has heavier tails.
- Theorem 6 needs noise with mean 0, so it does not cover flat stretches. It was not checked on real tables.
- "Errors are in flat stretches" is a link seen in 3 tables, two of them with the same rows. It is strong, but it is not a proof of cause.
- Only the usual level is in the model.

Code: `src/rowfix_limits2.py`.
