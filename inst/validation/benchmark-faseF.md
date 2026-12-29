# germinaFlow Fase F benchmark (serial vs workers)

- Date (UTC): 2026-12-28 20:54
- R: R version 4.6.2 (2026-10-29) | germinaFlow: 0.6.0.9006
- Machine: Linux 7.0.0-58-generic; detectCores(logical = FALSE) = 4, detectCores(logical = TRUE) = 4 (shared/loaded machine: absolute speedups are indicative, not a hardware claim)
- Load average at end of run (/proc/loadavg): 2.08 3.57 2.28 1/453 6671
- PSOCK forced check (2 workers, TTE draw closure, B = 20): identical to serial = TRUE
- One timed run per configuration, fixed seeds; equivalence by 
  identical() against the serial run (power table excluding 
  elapsed-time columns).

| workload | workers | backend | secs | speedup vs serial | identical |
|---|---:|---|---:|---:|---|
| GF_bootstrap TTE B=199 | 1 | serial | 15.150 | 1.00 | TRUE |
| GF_bootstrap TTE B=199 | 2 | mclapply | 12.176 | 1.24 | TRUE |
| GF_bootstrap TTE B=199 | 4 | mclapply | 12.976 | 1.17 | TRUE |
| GF_power sandwich NREP=100 | 1 | serial | 12.485 | 1.00 | TRUE |
| GF_power sandwich NREP=100 | 2 | mclapply |  9.594 | 1.30 | TRUE |
| GF_power sandwich NREP=100 | 4 | mclapply | 10.391 | 1.20 | TRUE |
| GF_bootstrap indices B=999 | 1 | serial |  0.559 | 1.00 | TRUE |
| GF_bootstrap indices B=999 | 2 | mclapply |  0.599 | 0.93 | TRUE |
| GF_bootstrap indices B=999 | 4 | mclapply |  0.743 | 0.75 | TRUE |

Interpretation: on this shared VM (4 visible cores, CPU quota well
below that, load average recorded above) 2 workers give ~1.2-1.3x on
the engine-refit workloads and 4 workers add nothing; cheap indices
replicates are slower in parallel (fork overhead). Equivalence
(identical) held on every workload, including the forced PSOCK
check. Re-run on an unloaded machine before quoting speedups.
