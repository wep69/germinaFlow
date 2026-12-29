**Table 6. Example 5 (workflow, no exported CV function): leave-one-experimental-unit-out prediction of final germinability, 32 dishes.**

| Predictor | RMSE [95% CI] | MAE [95% CI] | Bias |
|---|---|---|---|
| Design-cell mean (leave-one-unit-out) | 0.132 [0.095, 0.167] | 0.101 [0.073, 0.133] | -0.000 |
| Overall mean (leave-one-unit-out) | 0.182 [0.148, 0.211] | 0.153 [0.119, 0.185] | -0.000 |
| Planted mu (oracle, not a predictor) | 0.120 [0.091, 0.148] | 0.096 [0.071, 0.122] | 0.008 |

*Note.* RMSE/MAE intervals are percentile 95% CIs from a paired bootstrap resampling the 32 held-out dishes (B = 2000; same resamples for every row, so rows are correlated -- compare predictors via the improvement interval, not CI overlap). Improvement of cell-mean over overall-mean: RMSE 0.050 [0.007, 0.092], MAE 0.052 [0.013, 0.090]. The oracle row uses the planted mu and bounds what any cell-level predictor can achieve given dish heterogeneity (kappa = 15) plus binomial noise at 50 seeds.

