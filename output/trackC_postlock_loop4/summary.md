# Track C loop 4 analysis output

Mode: **real**. Plan: `paper/trackC_plan_loop4_2026-12-13.md`. Bootstrap unit: patient, B = 2000, failed resamples {'OS': 0, 'PFI': 0}.

## Table 1 (C0 + events among flippers)

| label | n | discordant | kappa | OS ev. flippers | PFI ev. flippers |
|---|---|---|---|---|---|
| absolute | 137 | 9 | 0.864 | 8 | 6 |
| gistic | 140 | 18 | 0.74 | 15 | 10 |

Estimator per endpoint: {'OS': 'firth', 'PFI': 'firth'}

## C1

- absolute: not estimable (gate)
- gistic: not estimable (gate)

## C2

- OS: HR 1.02, bootstrap 95% CI 0.67-1.48, label **excludes_published** (n 140, events 107, firth); benchmark single study Ma 2020 OS HR 1.57
  - MGMT tipping: label at 0 = excludes_published, changes at delta None / None
  - selection sensitivity: (a) HR 0.91, (b) HR 0.87; population-dependence flag False
  - HR range under caller uncertainty (absolute): 0.95-1.16
  - HR range under caller uncertainty (gistic): 0.93-1.16
- PFI: HR 1.16, bootstrap 95% CI 0.76-1.70, label **inconclusive** (n 123, events 107, firth); benchmark single study Ma 2020 OS HR 1.57
  - MGMT tipping: label at 0 = inconclusive, changes at delta None / None
  - selection sensitivity: (a) HR 0.99, (b) HR 0.90; population-dependence flag True
  - HR range under caller uncertainty (absolute): 1.06-1.26
  - HR range under caller uncertainty (gistic): 1.05-1.34

Runtime 3069.3 s. Software: numpy implementations replace R mice/coxphf/coxphw (R not installed); equality with the R packages is not verified.
