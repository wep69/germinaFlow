**Table 4. Example 3: hydrotime parameters (shifted-exponential model, drcSeedGerm::HTE1 via drcte).**

| Parameter | Unit | Planted truth | Estimate [95% CI] | Identified |
|---|---|---|---|---|
| G | proportion | 0.900 | 0.895 [0.871, 0.915] | yes |
| Psib | MPa | -1.500 | -1.509 [-1.539, -1.480] | yes |
| sigmaPsib | MPa | 0.300 | 0.269 [0.222, 0.325] | yes |
| thetaH | MPa*days | 1.800 | 1.821 [1.728, 1.919] | yes |
| b | dimensionless | 3.000 | 3.049 [2.846, 3.267] | yes |
| Psib50 (derived) | MPa | -1.292 | -1.323 [-1.344, -1.302] | yes |

*Note.* Psib is the threshold where plateau and median rate reach zero, NOT Psib(50); the derived Psib(50) = Psib + sigmaPsib*log(2) carries its own interval. Intervals: t-inflated bootstrap resampling dishes within water-potential strata (B = 199).

