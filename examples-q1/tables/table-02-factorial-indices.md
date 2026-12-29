**Table 3. Example 2: classical indices in a blocked 2 x 2 factorial (lot x priming, 6 blocks).**

| Cell | Index | Planted truth* | Estimate [95% CI] | n units (defined) |
|---|---|---|---|---|
| lotA:untreated | grp | 87.69 | 86.00 [80.06, 91.94] | 6 (6) |
| lotA:untreated | mgt | 5.36 | 5.42 [4.93, 5.92] | 6 (6) |
| lotA:untreated | t25 | 3.63 | 3.45 [3.26, 3.64] | 6 (6) |
| lotA:untreated | t50 | 4.60 | 4.59 [4.14, 5.03] | 6 (6) |
| lotA:untreated | t75 | 5.83 | 6.04 [5.20, 6.89] | 6 (6) |
| lotA:untreated | uniformity | 4.27 | 5.01 [3.78, 6.24] | 6 (6) |
| lotA:primed | grp | 94.99 | 94.67 [92.12, 97.21] | 6 (6) |
| lotA:primed | mgt | 3.98 | 4.07 [3.84, 4.31] | 6 (6) |
| lotA:primed | t25 | 2.58 | 2.70 [2.51, 2.89] | 6 (6) |
| lotA:primed | t50 | 3.27 | 3.42 [3.23, 3.60] | 6 (6) |
| lotA:primed | t75 | 4.14 | 4.20 [3.91, 4.50] | 6 (6) |
| lotA:primed | uniformity | 3.03 | 3.14 [2.72, 3.55] | 6 (6) |
| lotB:untreated | grp | 71.21 | 71.33 [65.60, 77.07] | 6 (6) |
| lotB:untreated | mgt | 6.07 | 5.94 [5.42, 6.47] | 6 (6) |
| lotB:untreated | t25 | 4.20 | 4.14 [3.85, 4.42] | 6 (6) |
| lotB:untreated | t50 | 5.32 | 5.18 [4.70, 5.67] | 6 (6) |
| lotB:untreated | t75 | 6.73 | 6.50 [5.66, 7.35] | 6 (6) |
| lotB:untreated | uniformity | 4.93 | 4.92 [3.78, 6.06] | 6 (6) |
| lotB:primed | grp | 81.94 | 82.67 [77.09, 88.25] | 6 (6) |
| lotB:primed | mgt | 4.62 | 4.35 [4.12, 4.58] | 6 (6) |
| lotB:primed | t25 | 3.07 | 2.91 [2.60, 3.21] | 6 (6) |
| lotB:primed | t50 | 3.89 | 3.62 [3.34, 3.90] | 6 (6) |
| lotB:primed | t75 | 4.92 | 4.56 [4.29, 4.83] | 6 (6) |
| lotB:primed | uniformity | 3.60 | 3.29 [2.97, 3.62] | 6 (6) |

*Note.* *Planted truth for time quantiles averages the planted block multipliers on the median; grp truth is block-averaged and includes the 12-day cut-off. mgt truth is the INSPECTION-DAY estimand E[ceil(T) | T <= 12] (block-averaged), because mgt = sum(n_k k)/G scores each seed at the day it was first seen, not its continuous germination time: it exceeds the continuous mean median*exp(sigma^2/2) by lotA:untreated 0.47, lotA:primed 0.50, lotB:untreated 0.41, lotB:primed 0.49 d across cells (ceiling, partly offset by day-12 truncation), so comparing mgt with the continuous mean would manufacture a spurious ~0.5 d 'bias'. t25/t50/t75 are interpolated times to 25/50/75% of the FINAL germinated count in each unit (quantile_basis = "final_germinated"), not of seeds sown; uniformity = t90 - t10 on the same basis. Intervals: between-unit t over the 6 rolls per cell.

