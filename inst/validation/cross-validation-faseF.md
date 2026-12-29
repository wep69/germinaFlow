# germinaFlow Fase F cross-engine validation

- Date (UTC): 2026-12-28 20:48
- R: R version 4.6.2 (2026-10-29)
- germinaFlow: 0.6.0.9006 (source tree via load_all)
- drcte: 1.0.65 | drcSeedGerm: 1.0.1 | survival: 3.8.12
- germinationmetrics: 0.1.10 (loadable: TRUE)
- icenReg: ABSENT (validation only, not a Suggests)
- future: 1.83.0 | mirai: ABSENT (neither required: base `parallel` backend, Fase F)

## 1. drcte::drmte() direct vs GF_tte()

- Model: saturated b/d/e by cell, log-logistic, d <= 1, partial interval counts (adapter data, 132 rows).
- max |coef difference|: 0
- |logLik difference|: 0
- Verdict: PASS (identical engine fit)

## 2. germinationmetrics parity (per experimental unit)

| GF index | germinationmetrics | max abs diff over 12 units |
|---|---|---|
| grp | GermPercent | 7.11e-15 |
| gsi | GermSpeed | 0 |
| mgt | MeanGermTime | 0 |
| mgr | MeanGermRate | 2.78e-17 |
| var_time | VarGermTime | 0 |
| cvg | CVG | 3.55e-15 |
| synchrony | GermSynchrony | 0 |
| uncertainty | GermUncertainty | 0 |
| t50 | t50(method = "farooq") | 0 |

Documented divergences (definition differences, not errors):

- **Timson**: `TimsonsIndex` sums cumulative germination % over inspections; GF `timson` divides that sum by the last inspection time (ratio = t_last). Compare after rescaling.
- **CV of germination time**: `CVGermTime` is a proportion; GF `cv_time` is a percent (x100).
- **t50**: GF `t50` (final-germinated basis, linear interpolation) equals `t50(method = "farooq")`; `method = "coolbear"` is a different interpolation and differs. GF `t50_of_denominator` (denominator basis) has no direct germinationmetrics counterpart.
- **Uniformity**: `CUGerm` (coefficient of uniformity of germination) is not GF `uniformity` = t90 - t10 on the declared basis; do not compare them as the same estimand.
- **GermIndex / GermValue**: no GF equivalent (composite indices deliberately not reproduced).
- germinationmetrics returns point indices per unit with no declared design; GF adds between-unit uncertainty. Parity above is at the per-unit point-value level only.

## 3. icenReg (validation only)

MISSING: icenReg is not installed/loadable here (version: ABSENT), so no icenReg comparison was run and none is claimed. Planned comparison when available: interval-censored log-logistic regression (`icenReg::ic_par`, Surv(t_start, t_end, type = "interval2") ~ cell, count-weighted) against the GF no-cure submodel (GF_tte_diag() AFT), because icenReg has no never-germinating fraction: agreement is expected on the event-time distribution conditional on germinating, while GF_tte()'s d has no icenReg counterpart and must not be compared as if it did. icenReg stays out of Suggests until that comparison has actually been executed and a minimum tested version exists.

## Minimum tested Suggests versions (this run)

- drcte >= 1.0.65, drcSeedGerm >= 1.0.1, germinationmetrics >= 0.1.10 (declared in DESCRIPTION; older versions untested).
- icenReg: no minimum declared (absent, untested).

Overall: PASS (with MISSING/MANUAL items above where stated)
