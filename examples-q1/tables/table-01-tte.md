**Table 1. Example 1: interval-censored time-to-event estimands by treatment (log-normal model, common shape).**

| Cell | Estimand | Planted truth | Estimate [95% CI] | n units | Flag |
|---|---|---|---|---|---|
| control | d | 0.350 | 0.351 [0.302, 0.403] | 8 |  |
| control | e | 7.000 | 6.902 [6.394, 7.450] | 8 |  |
| control | T25 | 5.528 | 5.510 [5.087, 5.968] | 8 |  |
| control | T50 | 7.000 | 6.902 [6.394, 7.450] | 8 |  |
| control | T75 | 8.864 | 8.646 [8.013, 9.329] | 8 |  |
| control | P(14) | 0.342 | 0.345 [0.296, 0.398] | 8 |  |
| scarified | d | 0.850 | 0.843 [0.795, 0.881] | 8 |  |
| scarified | e | 4.000 | 3.873 [3.728, 4.023] | 8 |  |
| scarified | T25 | 3.159 | 3.092 [2.992, 3.194] | 8 |  |
| scarified | T50 | 4.000 | 3.873 [3.728, 4.023] | 8 |  |
| scarified | T75 | 5.065 | 4.851 [4.624, 5.090] | 8 |  |
| scarified | P(14) | 0.850 | 0.842 [0.795, 0.881] | 8 |  |
| GA | d | 0.650 | 0.635 [0.594, 0.675] | 8 |  |
| GA | e | 5.000 | 4.695 [4.421, 4.987] | 8 |  |
| GA | T25 | 3.949 | 3.748 [3.529, 3.981] | 8 |  |
| GA | T50 | 5.000 | 4.695 [4.421, 4.987] | 8 |  |
| GA | T75 | 6.331 | 5.882 [5.516, 6.272] | 8 |  |
| GA | P(14) | 0.649 | 0.635 [0.594, 0.675] | 8 |  |

*Note.* d = germinable fraction; e = T50 = median time of the germinable fraction (days); P(14) = absolute proportion germinated by day 14. Intervals: t-inflated bootstrap SD resampling dishes (B = 199). The Figure 1 curve band is a pointwise bootstrap PERCENTILE band from the same refits, not this t-inflated interval. Flags from GF_table(): none.

