**Table 5. Example 4 (GF_bayes()): Beta-binomial partial pooling of final germinability, prior sensitivity.**

| Prior | Cell | Planted mu | Posterior mean mu [95% CrI] | 95% HDI | Kappa median (truth 12) | Raw mean |
|---|---|---|---|---|---|---|
| physiological | control | 0.35 | 0.328 [0.240, 0.430] | [0.240, 0.420] | 16.3 | 0.320 |
| physiological | primed | 0.75 | 0.700 [0.580, 0.800] | [0.590, 0.805] | 8.7 | 0.708 |
| weak | control | 0.35 | 0.329 [0.235, 0.440] | [0.235, 0.430] | 13.2 | 0.320 |
| weak | primed | 0.75 | 0.696 [0.560, 0.805] | [0.575, 0.810] | 7.1 | 0.708 |
| flat | control | 0.35 | 0.328 [0.230, 0.440] | [0.230, 0.430] | 13.2 | 0.320 |
| flat | primed | 0.75 | 0.697 [0.555, 0.810] | [0.570, 0.815] | 6.6 | 0.708 |

*Note.* GF_bayes() is exported in germinaFlow 0.7.0 (new export; engine = "grid" here). Priors: physiological Beta(2,2) on mu, log-normal kappa (median 20); weak Beta(1.5,1.5), kappa median 10; flat Beta(1,1), kappa median 5. Grid posterior, no MCMC. Final germinability only — no time-to-event structure.

