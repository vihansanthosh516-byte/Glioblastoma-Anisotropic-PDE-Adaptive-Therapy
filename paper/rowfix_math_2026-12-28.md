# When can misplaced gene names be repaired at all?

**Short answer.** If the rows are still in a known order, a short stretch of rows is enough to find its place: about 2 ln(M) / I rows, where M is the number of possible places and I is the information in one row. If the order is lost, the usual levels alone cannot repair the table. The theorems need independent rows. Real tables break this, and need several times more rows.

Status: proofs written with the help of an AI assistant (Claude), checked by simulation, not checked by a mathematician.

## Model
Each probe name k has a usual level y_k. The y_k are independent standard normal and known (from the correct table). A stretch of L rows has values

x_i = r y_{a(i)} + sqrt(1 - r^2) z_i,  z_i independent standard normal,

where a(i) is the true name of row i and 0 < r < 1. The true naming a is one of M candidates (each name order with each shift). Every candidate uses a name at most once.

Write **s = 1 / sqrt(1 - r^2)** and **I = ln s** (the information that one row gives about its name, in nats).

The best method takes the candidate with the smallest sum of (x_i - r y_{name})^2.

## Theorem 1: enough rows
Let the candidates differ from the true naming in all L rows. Then

**P(wrong place) <= (M - 1)/2 * s^(-L/2).**

So L >= 2 ln(M / (2 e)) / I rows give an error of at most e. If the candidates are shifts of one order, the better bound (M - 1)/2 * ((1 + s)/2)^(-L) holds.

*Proof.* Take one wrong candidate b. Let d_i = y_{a(i)} - y_{b(i)}. Given y, the wrong candidate wins with probability Q(r |d| / (2 sqrt(1 - r^2))) <= (1/2) exp(-c |d|^2), with c = r^2 / (8 (1 - r^2)), so 8c = s^2 - 1.

Write d = D y. Each row of D has one +1 and one -1, and each name is in at most two rows. So D D^T has trace 2L, and all its eigenvalues v lie in [0, 4] (D is the edge matrix of a graph in which each point has at most two edges). For a normal vector,

E exp(-c |D y|^2) = det(1 + 2c D D^T)^(-1/2).

The function ln(1 + 2c v) is concave and is 0 at v = 0. So on [0, 4] it is at least (v/4) ln(1 + 8c) = (v/2) ln s. The sum over all eigenvalues is at least (2L/2) ln s = L ln s. So the expected value is at most s^(-L/2). Adding over the M - 1 wrong candidates gives the first bound.

For a shift by k, the graph has no circles. It is a set of chains, and D D^T has 2 on the diagonal and -1 between neighbors in a chain. The determinant for a chain of m rows follows t_m = (1 + 4c) t_{m-1} - 4c^2 t_{m-2}. The roots are ((s + 1)/2)^2 and ((s - 1)/2)^2, so t_m >= ((s + 1)/2)^(2m). Over all chains the rows add up to L. QED

## Theorem 2: too few rows
If all M places are equally likely, then for **every** method

**P(wrong place) >= 1 - (L I + ln 2) / ln M.**

*Proof.* Fano's inequality. Given y, the information in x about the place is at most the sum over rows of h(x_i) - h(x_i | y, place) = (1/2) ln(1 / (1 - r^2)) = I. QED

So fewer than about ln(M) / I rows can never be enough. At 2 ln(M) / I rows the bound of theorem 1 is 1/2, and with 6 / I rows more it is 2.5%. So for large M the gap is a factor of 2. (Corrected 2026-12-31. The first version said that 2 ln(M) / I rows are "always enough", which was too strong.) In the simulation 5% error was reached at 1.4 to 2.2 times ln(M) / I (on a coarse grid of L).

## Theorem 3: without an order it does not work
Let the n rows be in a random order. For every method that uses one level per row, the chance to name at least the share f of the rows right is at most

**(n I + ln 2) / ln((f n)!).**

*Proof.* Fano's inequality for balls: at most n! / (f n)! orders agree with a given one in at least f n rows, and the information is at most n I. QED

Example: n = 54,675 and r = 0.9. The chance to name half of the rows right is at most 18%, for any method. One row must carry about ln(n) nats, but it carries 0.83. This is why rowfix gives no names to a table in random order. (With many independent clues per row, the information adds up, and this limit is weaker.)

## Theorem 4: the price of a slip
Let a slip be known up to one row, with both names equally likely for that row. The smallest possible error for that row is

**1/2 - arctan(r / sqrt(2 (1 - r^2))) / pi.**

*Proof.* The error given y is Q(r |g| / (2 sqrt(1 - r^2))), where g is the difference of two independent levels, normal with variance 2. For standard normal G, E Q(b |G|) = 1/2 - arctan(b)/pi. QED

For r = 0.9 this is 0.19 rows for each slip. So slips cost almost nothing by themselves. 60 slips cost at least about 11 rows of 54,675 if all rows must get a name.

## Check 1: simulation
`output/rowfix_limits_sim_2026-12-28.json`: r from 0.5 to 0.95, M = 1,000 and 20,000, 2,000 stretches per case. All 136 cases are between the bounds (up to 3 standard errors). Theorem 4: formula and simulation differ by less than 0.001.

## Check 2: three real practice tables
`output/rowfix_limits_real_2026-12-28.json`, 200 stretches per point, all name orders and all shifts.

| Table | r | M | Theorem 1: rows for 5% error | Real values, rows shuffled: error at L = 50 | Real order: error at L = 50 | at 100 | at 300 |
|---|---|---|---|---|---|---|---|
| GSE5281 | 0.743 | 328,008 | 75 | 2.5% | 37.0% | 6.0% | 0.0% |
| GSE50161 | 0.757 | 84,172 | 64 | 1.0% | 43.5% | 21.0% | 10.5% |
| GSE100935 | 0.813 | 328,008 | 56 | 0.5% | 31.5% | 14.0% | 1.0% |

- **Rows shuffled** (names and values together, so neighbors have nothing in common): all three have no errors at L = 100, as the theorem says.
- **Real order: Theorem 1 is broken.** It promises 5% at 56 to 75 rows, but the real error at 100 rows is 6% to 21%. In GSE50161 it is still 6.5% at 600 rows.

The only difference between the two lines is the order of the rows. So the model is wrong in one point: neighbors are not independent, or whole stretches carry little information. We did not test which of the two it is.

**What it means for the tool.** Fixed windows are not safe in real tables, not even long ones. This supports a method that carries evidence from one stretch to the next and may refuse, as rowfix does. It does not prove that rowfix is the best such method.

## Is this math new?
Mostly not. The tools (likelihood ratio, normal determinants, Fano) are standard. Limits for matching two correlated tables are known: Cullina, Mittal, Kiyavash 2018 (arXiv 1805.03829), Dai, Cullina, Kiyavash 2019 (arXiv 1903.01422, conditions on mutual information), and for lost or repeated entries Bakirtas and Erkip 2023 (arXiv 2301.06796). Theorem 3 is close to these. We did not find the bound of Theorem 1 for a mixed list of orders and shifts, or its use for gene names. But we read only abstracts, and the search was small. Say "a short proof for our problem", not "a new theorem".

## Limits
- Real tables break the independence that the theorems need.
- Only one clue (the usual level) is in the model. rowfix also uses spread and partner genes.
- The theorems are about one stretch without a slip inside. There is no theorem for the whole path yet.
- Practice tables only. Not a locked test.

Code: `src/rowfix_limits.py`.
