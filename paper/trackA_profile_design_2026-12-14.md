# Selecting a DNA batch while bounding uncertainty in calibration checks

**Mathematical proposal for review.** A research archive can seek whole-gene losses while retaining a way to quantify what the deferred specimens could change about its RNA risk estimates. The result below bounds an observable score from a logistic calibration analysis. It does not guarantee good calibration, identify an unknown clinical genotype, guarantee yield or replace a confidence interval. No new cohort is used.

## Two compatible completions

Fix the finite RNA log odds $x_i$ for a queue of $n$ specimens. Select $k$ specimens in batch $A$. At most $h$ selected DNA assays may remain unknown. Unselected specimens remain unknown. Let $y_i$ be the binary result under a complete interpretable reference. For assay failures this is a sensitivity analysis that posits the existence of a binary outcome. If the assay cannot define such an outcome, these bounds cannot support a biological claim.

At fixed slope $b>0$, choose the intercept $a$ such that $\sum p_i=t$, with $p_i=\mathrm{expit}(a+b x_i)$. Define $F_t(b)=\sum x_i p_i$, extending to $F_0=0$ and $F_n=\sum x_i$ by continuity. The profile score is

$$
G_b(y)=\sum_i x_i y_i-F_{\sum_i y_i}(b).
$$

For nonconstant scores and both outcomes, the profile log likelihood is strictly concave at finite slopes. Under a finite fit, the sign of $G_b$ locates the fitted slope relative to $b$. A positive score at the lower boundary and a negative score at the upper boundary force a unique finite root inside. Zero at a constant-label limit is uninformative. Never count a nonidentifiable or infinite slope as success.

Define $W_b(A,h)$ as the maximum difference between $G_b$ in two full binary assignments that disagree on at most $h$ members of $A$. They therefore could have produced identical observed answers after a permitted failure pattern. Maximize **before** seeing any answers. This includes the case in which the two completions have different prevalences. For a set of two positive slope limits take $W=\max_b W_b$. On a fixed queue and fixed prediction vector compare allocations with the same units. Shorter widths across rescaled or collapsed risk scores are not evidence of improvement.

## Exact reduction

Let $P$ be entries changing from zero to one, $N$ those changing from one to zero, $c=|P|$, $d=|N|$ and $s$ the number of shared ones outside $P\cup N$. Then

$$
G_b(y)-G_b(z)=\sum_{i\in P}x_i-\sum_{i\in N}x_i+F_{s+d}-F_{s+c}.
$$

All disjoint sets with $|(P\cup N)\cap A|\le h$ and all integer $s$ between zero and $n-c-d$ are possible. Fail the selected differing entries and put any $s$ ones on the common entries. The capacity is an upper bound. Additional failed entries can always have matching outcomes.

For $0<t<n$ put $w_i=p_i(1-p_i)$. Differentiating with respect to $t$ gives $F'_t=E_w(x)$ and $F''_t=\operatorname{Cov}_w(x,1-2p)/\sum w_i\le0$, since the second argument is decreasing in the first. Thus $F$ is concave on the closed interval. The maximizing shared count is zero for $d\ge c$ and $n-c-d$ for $d<c$. The case $c=d$ needs no correction. These results agree with a [separate proof check](../output/trackA_profile_proof_review.md).

For a fixed sorted unknown set $U$ with $m$ entries, let $H_j$ and $L_j$ be the sums of its largest and smallest $j$ log odds, with empty sums zero. For given $c,d$ choose opposing tails of $U$. They are disjoint when $c+d\le m$. The two branches reduce to

$$
\max_{0\le d\le m}\left\{F_d-L_d+
 \max_{0\le c\le\min(d,m-d)}(H_c-F_c)\right\}
$$

and

$$
\max_{1\le c\le m}\left\{H_c+F_{n-c}+
 \max_{0\le d\le\min(c-1,m-c)}(-L_d-F_{n-d})\right\}.
$$

The larger value is sharp. Prefix maxima evaluate the inner expressions in linear time per sorted unknown set once $F$ is available. For $m=0$ use width zero. Store the maximizing counts to reconstruct the two completions.

**Only $h+1$ failure sets need inspection.** For a maximizing pair of completions take $j=|P\cap A|$. Replace the tested members of $P$ by the $j$ largest selected scores, and those of $N$ by the $|N\cap A|$ smallest. The two extreme groups are disjoint under the failure budget, the count correction is unchanged, and the linear term cannot fall. Allow the $h-j$ lowest selected entries to fail together with the $j$ highest. This set includes all selected entries that need to disagree. Additional unknowns cannot lower a maximum. A deterministic order resolves equal values. Conversely each such failure set is permitted. Sorting once and merging each pair of failed tails with the deferred list gives $O((h+1)n)$ operations per batch and slope after the profile table and ordering are available. This is a separation algorithm for a fixed batch. It does not prove that searching over all batches is fast.

**Decision formulation.** At a fixed cap $B$, a pair of assignments whose difference exceeds $B$ rules out every batch having at most $h$ selections from their disagreement set $D$. Add the covering constraint $\sum_{i\in D}a_i\ge h+1$ for binary selection variables $a_i$. If $|D|\le h$ a cap is impossible. Conversely any violating batch produces such a pair by the reduction. Use ordinary integer programming or brute force as an independent control. A minimum-width objective can include a minimum predicted yield or a maximum tolerated loss relative to the highest predicted risks. These constraints control a sum of predictions. Actual DNA findings must be evaluated separately.

**After partial testing.** Condition on known labels. For observed positive count $u$, observed log-odds sum among positives $v$ and $r$ additional positives, the minimum and maximum profile scores are $v+L_r-F_{u+r}$ and $v+H_r-F_{u+r}$. Take extrema over all $r$. Never use a presumed prevalence to narrow the result. At full reference availability $m=0$ both agree with the observed score. Slope uncertainty can remain large at small width when curvature is weak.

## Falsification on artificial score grids

The [exhaustive code](../src/trackA_profile_identities.py) groups every binary assignment by its observed bits independently of the closed forms. In [2,994 nonconstant grids of six scores](../output/trackA_profile_identities.json), selecting three at a time, the largest discrepancy over 245,508 checks of the formula at slopes 0.8 and 1.2 was below $4\times10^{-15}$ in double precision. Across 179,640 batch and failure-budget combinations the failure reduction matched enumeration exactly. These repeated grid comparisons test algebra, not a population of patients.

The same [grid output](../output/trackA_profile_identities.json) also tests whether a simpler rule always suffices. At a predicted yield floor of 90% of the top three predictions and allowance for one failure, 680 grids admitted a strictly narrower width than the best feasible union of high and low tails, using tolerance $10^{-8}$. In the largest-gap example, the selected positions change from (3,4,5) to (1,4,5) in zero-based increasing score order. Width falls from 8.688 to 7.860, while the predicted yield falls from 1.982 to 1.787. This example was selected for its large gap. It provides a counterexample to equivalence, with no estimate of the expected gain on new specimens. No real batch size, failure rate or acceptable yield sacrifice follows from these choices.

## Scope of an originality claim

The [prior-art scout](../output/trackA_scout_luna_partial_calibration.md) covers selective verification and sampling for logistic models. [Garnett and colleagues](https://arxiv.org/abs/1206.6406) studied active search and surveying. [Tan and Heagerty](https://arxiv.org/abs/2011.14529) studied score-based sampling for updating. [Recent AUC bounds](https://arxiv.org/abs/2612.01729) already sort unknown labels and consider adversarial completions. The [search log](../output/trackA_finish_v2_queries1.tsv) covers these and adjacent work. The candidate distinction to challenge is the exact reduction for **different unknown class totals in the same paired calibration comparison under an adversarial number of failed confirmations**, then optimization under an assay-yield constraint. No claim for inventing sorting, logistic scores, robust covers, greedy selection, duality or targeting extreme values. A more precise adversarial criterion can still be scientifically irrelevant. A useful method needs independent evidence of changed decisions and retained confirmed yield.
