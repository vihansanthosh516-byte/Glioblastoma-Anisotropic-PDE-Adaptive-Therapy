# Profile-score design review

Assume finite real logits, finite fixed b > 0, n ≥ 1, 0 ≤ h ≤ k ≤ n, and binary labels. Define F_0 = 0 and F_n = sum_i x_i by limits. All claims below concern this fixed-b score, with arbitrary labels and arbitrary failures.

## Exact witness formula

For two labelings y and z, let P be the indices with (y,z)=(1,0), N those with (0,1), and s the number of common ones. Then

G_b(y) - G_b(z) = sum_P x_i - sum_N x_i + F_(s+d) - F_(s+c),

where c=|P| and d=|N|. Agreement on revealed labels is possible after at most h failures precisely when |(P ∪ N) ∩ A| ≤ h. For sufficiency, fail the selected differing indices and choose any s remaining indices as common ones. All other selected labels agree. Because swapping y and z reverses the sign, the maximum signed difference is the maximum width. Thus the proposed formula is exact, including c or d zero and the empty witness.

For 0<t<n the intercept is unique. With w_i=p_i(1-p_i), W=sum w_i, and w-normalized expectation E_w, differentiation gives dF/dt=E_w[x] and d²F/dt²=Cov_w(x,1-2p)/W ≤ 0. The inequality follows because p increases with x for b>0. Continuity at both endpoints extends concavity to [0,n]. Hence F_(s+d)-F_(s+c) is nonincreasing in s when d≥c and nondecreasing when d<c. The maxima are attained at s=0 and s=n-c-d respectively. For d=c the term is zero. The optimal witness value is

* d≥c: sum_P x_i - sum_N x_i + F_d - F_c.
* d<c: sum_P x_i - sum_N x_i + F_(n-c) - F_(n-d).

One cannot assume c≤d for the signed maximization in general. Swapping labels changes the sign, and the intercept correction need not be symmetric under complementing labels.

## Exact separation

For each feasible pair (c,d), a maximum-cost flow assigns each index to P, N, or neither. Source arcs to the selected and unselected groups have capacities h and n respectively, then group-to-index arcs have capacity 1. Index-to-P and index-to-N arcs have capacity 1 and costs +x_i and -x_i. The P and N exits require exactly c and d units. Send c+d units. This gives the linear term, and the formula above adds the constant. Infeasible pairs are skipped. The best witness over O(n²) pairs is an exact separation oracle.

There is also an O(n)-flow version. For d≥c, fix c, require c units at P, and require at least c at N. N's first c exit units have cost zero, and further unit-capacity exits have costs F_j-F_(j-1), j=c+1,…,n-c. These costs are nonincreasing, so a maximizing flow uses a prefix of the optional exits. Their sum is F_d-F_c. For d<c, fix d, require d units at N and at least d+1 at P. Give the mandatory d+1 P units total bonus F_(n-d-1)-F_(n-d), and additional P exits costs F_(n-j)-F_(n-j+1) for j=d+2,…,n-d. These costs are also nonincreasing and sum with the bonus to F_(n-c)-F_(n-d). The index capacity and selected-group cap still apply. Skip infeasible fixed counts. The lower bounds on mandatory exits can be implemented by standard flow lower bounds. In both cases send n units with a direct zero-cost source-to-sink bypass of capacity n for unused units. Only units assigned to P or N pass through the selected-group cap.

## Selection and scope

Let q_i be a binary selection variable with sum q_i=k. Each witness with value >B imposes sum_(i in P∪N) q_i ≥ h+1. These cuts are necessary and sufficient for the width bound, as long as separation is complete and comparisons are reliable. A violated witness from the flow oracle separates an incumbent. A finite cutting-plane integer program is exact if solved to proven optimality or feasibility as appropriate. This does not establish that the outer selection problem is polynomial or that runtime at n≥200 will be practical. Report the solver bound, gap, tolerances and termination condition. If h=k, all selected labels may fail and the width is the unobserved full range, independent of A. If h≥|P∪N| for a violating witness, its cut is impossible, proving infeasibility. Fixed-b separation is polynomial in the arithmetic model; floating-point sigmoid evaluation and strict >B comparisons need explicit error control or a stated numerical tolerance. Near-boundary witnesses require higher precision or conservative bounds.

## Invalid slope and failures

At b=0, F_t=t mean(x) and the score reduces to sum_i (x_i-mean(x))y_i; the same formula works. For b<0, F is convex and the maximizing endpoint reverses. A nonfinite or undefined fitted slope is outside this fixed finite-b claim. Constant logits give G=0 for all labels and every b, so slope is unidentifiable. Fitting an intercept at t=0 or t=n uses a limit, not a finite intercept. Separation or nonidentifiability of a fitted slope must be reported separately. A zero score alone does not establish a finite or identifiable fitted slope. The score-width bound is not a confidence interval for the fitted slope without additional curvature and sampling assumptions.

## Contribution

The useful contribution is the exact adversarial reduction from missing labels and unknown common labels to a capped assignment problem, plus its flow-based separation and valid selection cuts. The intercept-profile identity, covariance argument and network flow are standard ingredients. Novelty relative to prior literature is unverified; no literature search or empirical runtime assessment was performed.
