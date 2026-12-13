# Track A calibration precision planning

**Planning only.** A strict profile likelihood interval entirely inside [0.8, 1.2] requires at least 151 independent observations at 90% confidence and 214 at 95%. These are mathematical feasibility floors. The finish prompt's example calls for a point estimate of 0.8–1.2 with its CI reported. Full containment adds a stronger criterion at either confidence level. The gross-slope screen is also a planning scenario.

Inputs are mathematics and generated independent logistic observations. The [machine-readable result](trackA_finish_precision.json) contains all calculations and Monte Carlo intervals.

## Ideal design bound

Let $x_i=\operatorname{logit}(p_i)$, $\eta_i=a+bx_i$, and $w(z)=\operatorname{logistic}(z)\operatorname{logistic}(-z)$. Fit a free intercept and slope by unpenalized logistic maximum likelihood on the fixed prediction logits. Let $a,b$ denote a finite, identifiable joint MLE.

The local slope information after estimating the intercept is the Schur complement $I_{b\mid a}=\sum_i w(\eta_i)(x_i-\bar x_w)^2$, where $\bar x_w$ is the weighted mean. For $b\ne 0$, this equals $b^{-2}\sum_i w(\eta_i)(\eta_i-\bar\eta_w)^2$. It is bounded above by $b^{-2}\sum_i \eta_i^2 w(\eta_i)\le nC/b^2$. The maximum $C=\max_z z^2 w(z)$ occurs at either sign of the positive root of $z\tanh(z/2)=2$. Equality in the curvature bound requires balanced counts at the two maximizing logits.

The positive root is 2.399357281 and $C=0.439228840$.

Write $g(r)=\ell(ra,rb)$, with $\ell$ the log likelihood. Both fitted scores vanish, so $g'(1)=0$. For any $r>0$, $-g''(r)=\sum_i\eta_i^2w(r\eta_i)\le nC/r^2$. Integrating twice gives $g(1)-g(t)\le nC(t-1-\log t)$. The function $t-1-\log t$ has zero value and derivative at 1 and second derivative $1/t^2$.

For a positive endpoint $B$, take $t=B/b$ when $b\in(0.8,1.2)$. The fit at slope $B$ can choose intercept $ta$ or one with higher likelihood. Thus the profile statistic $LR(B)=2[\ell(a,b)-\sup_\alpha\ell(\alpha,B)]$ is at most $2nC(t-1-\log t)$. Strict containment requires both endpoint statistics to exceed the relevant one-degree-of-freedom $\chi^2$ cutoff. The fitted slope must first sit inside the band.

The lower endpoint bound increases with $b$ inside the band, and the upper decreases. The best minimum occurs where the bounds cross, at $b=(1.2-0.8)/\log(1.2/0.8)$. This slope is 0.986521385 and the smaller endpoint statistic cannot exceed 0.018011449460 times $n$.

| Profile interval | LR cutoff | Necessary strict n threshold | First integer eligible |
|---|---:|---:|---:|
| 90% | 2.705543 | n > 150.212422 | 151 |
| 95% | 3.841459 | n > 213.278716 | 214 |

The bound applies to the stated likelihood and cutoffs. Falling above the floor removes this impossibility. Actual information and power still depend on the design.

## Gaussian-logit expected information and normal approximation

Assume $X\sim N(0,\sigma^2)$ and $Y\mid X\sim\operatorname{Bernoulli}(\operatorname{logistic}(\beta X))$, with zero intercept and a correctly specified model. Symmetry gives $E[w(\beta X)X]=0$. Quadrature of $E[w(\beta X)X^2]$ gives the expected slope information per observation after estimating the intercept.

Approximate $\hat b$ by a normal variable with mean $\beta$ and standard error $s=[nE[w(\beta X)X^2]]^{-1/2}$. The point rule integrates this approximation over [0.8, 1.2] and reports a 95% interval. The gross-slope rule intersects [0.8, 1.2] with $(0.5+z_{0.975}s,\ 2.0-z_{0.975}s)$. The strict 90% rule integrates over $(0.8+z_{0.95}s,\ 1.2-z_{0.95}s)$. Empty ranges have probability zero.

| True slope | Logit SD | Info per obs. | n for 80% point | n for 80% point + gross | n for 80% strict 90% |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.5 | 0.052751 | 779 | 792 | 4059 |
| 1 | 1 | 0.144224 | 285 | 290 | 1485 |
| 1 | 2 | 0.242110 | 170 | 173 | 885 |
| 1 | 4 | 0.230994 | 178 | 181 | 927 |
| 0.5 | 0.5 | 0.059714 | — | — | — |
| 0.5 | 1 | 0.211004 | — | — | — |
| 0.5 | 2 | 0.576898 | — | — | — |
| 0.5 | 4 | 0.968441 | — | — | — |

The sample-size targets apply at true slope 1. The next table uses logit SD 2. A 95% Wald interval extends approximately one tabulated half-width from the estimate.

| True slope | n | 95% half-width | Point | Point + gross | Strict 90% |
|---:|---:|---:|---:|---:|---:|
| 1 | 18 | 0.939 | 32.4% | 0.0% | 0.0% |
| 1 | 84 | 0.435 | 63.3% | 43.2% | 0.0% |
| 1 | 102 | 0.394 | 68.0% | 54.0% | 0.0% |
| 1 | 200 | 0.282 | 83.6% | 83.6% | 0.0% |
| 1 | 400 | 0.199 | 95.1% | 95.1% | 25.4% |
| 1 | 900 | 0.133 | 99.7% | 99.7% | 80.9% |
| 0.5 | 18 | 0.608 | 15.5% | 1.3% | 0.0% |
| 0.5 | 84 | 0.282 | 1.8% | 1.8% | 0.0% |
| 0.5 | 102 | 0.256 | 1.1% | 1.1% | 0.0% |
| 0.5 | 200 | 0.182 | 0.1% | 0.1% | 0.0% |
| 0.5 | 400 | 0.129 | 0.0% | 0.0% | 0.0% |
| 0.5 | 900 | 0.086 | 0.0% | 0.0% | 0.0% |

## Finite-sample profile likelihood simulation

The simulation used logit SD 2, intercept 0, seed 20261213, and 1,500 independent replicates per row. Failed fits include single-class draws and threshold separation. Decision probabilities use every replicate as the denominator, with failures counted as zero passes. The simulation uses LR at the relevant slopes for CI containment, exclusion, and coverage. A finite fit here has a bounded profile interval.

| True slope | n | Fit failure | Point with 95% reporting | Point + gross | Strict 90% | Strict 95% | 95% coverage among finite fits |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 18 | 3.6% | 29.9% | 0.0% | 0.0% | 0.0% | 94.4% |
| 1 | 84 | 0.0% | 63.2% | 56.9% | 0.0% | 0.0% | 94.6% |
| 1 | 102 | 0.0% | 66.5% | 65.5% | 0.0% | 0.0% | 93.9% |
| 1 | 200 | 0.0% | 83.2% | 83.2% | 0.0% | 0.0% | 94.7% |
| 1 | 400 | 0.0% | 95.1% | 95.1% | 26.3% | 2.0% | 95.3% |
| 1 | 900 | 0.0% | 99.7% | 99.7% | 80.1% | 65.9% | 95.6% |
| 0.5 | 18 | 0.7% | 18.0% | 0.0% | 0.0% | 0.0% | 94.0% |
| 0.5 | 84 | 0.0% | 4.5% | 3.1% | 0.0% | 0.0% | 94.9% |
| 0.5 | 102 | 0.0% | 2.8% | 2.5% | 0.0% | 0.0% | 95.5% |
| 0.5 | 200 | 0.0% | 0.3% | 0.3% | 0.0% | 0.0% | 95.3% |
| 0.5 | 400 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 95.3% |
| 0.5 | 900 | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 94.8% |

The JSON reports 95% Wilson Monte Carlo intervals. With 1,500 draws, zero observed cases have an upper Wilson endpoint of 0.26%. All 13,896 numerical endpoint checks satisfied $LR(B)\le 2[g(1)-g(B/b)]\le 2nC(B/b-1-\log(B/b))$.

**Weakest assumption.** The synthetic design gives 50% expected prevalence and independent, correctly specified logistic outcomes. Actual prevalence, score spread, clustering, and model misspecification could change precision. The profile interval uses an asymptotic cutoff, and the fixed-SE normal approximation can be optimistic at small samples. Slope alone leaves calibration-in-the-large and local calibration unknown. These calculations cannot establish cohort eligibility, clinical calibration, or clinical usefulness.

For broader external-validation sample-size planning, see [Riley et al.](https://pubmed.ncbi.nlm.nih.gov/34031906/). The profile LR and information bounds are derived above.
