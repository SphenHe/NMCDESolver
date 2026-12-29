# Experiment guide

Use the [main CLI](../README.md) for individual IAEA-PWR-3D runs. The scripts below reproduce separate studies; their method numbers and error definitions are not interchangeable. Run each from its own directory in a scratch copy. Outputs are local and may be overwritten.

| Question | Start here | Local outputs |
|---|---|---|
| How do the three backends compare at a common error threshold? | [Convergence and timing](convergence/README.md) | `qcurve.csv`, `validated.csv`, `confirmed.csv` |
| How do pairing and resampling affect reverse walks? | [IAEA-PWR-3D variance study](WoSt-IAEA-PWR-3D/variance/README.md) | `diagnostics.csv`, `pointwise.csv` |
| What changes when paths are shared? | [Reverse-walk experiments](WoSt-IAEA-PWR-3D/reverse/README.md) | `ReverseStats.csv`, `ReverseProfiles.csv` |
| How does the deterministic reference compare to local sphere estimates? | [Finite-volume IAEA-PWR-3D](WoSt-3D/IAEA-PWR-3D/README.md) | `grid.csv`, `balls.csv`, `exact.csv` |
| Does a single material interface preserve flux and current? | [Two-group audit](WoSt-3D/audit/README.md) | `comparison.csv`, `current.csv` |
| Does a control variate improve the audit? | [Control variate](bench/README.md) | `summary.csv`, `memory.csv` |
| How do four single-group methods compare? | [Fixed-source benchmark](WoSt-3D/compare3/README.md) | `raw.csv`, `loose.csv`, `tight.csv` |

## Historical IAEA-PWR-3D results

The [52-run study](WoSt-IAEA-PWR-3D/README.md) used 40 generations, 6,144 histories per group and a 0.05 cm tolerance. The reference was a 2.5 cm finite-volume solution. Single-run RMSE aggregates squared errors before averaging. Mean-profile error averages normalized curves first. CPU time is the median for **one** process, not the cost of the mean.

| Tip (cm) | Method | Runs | Power RMSE (%) | Mean error (%) | CPU (s) | Peak MiB |
|---:|---|---:|---:|---:|---:|---:|
|280|Baseline|10|8.54|6.01|10.50|3.47|
|280|ESS|6|12.17|7.18|10.99|3.47|
|280|Paired|10|7.81|5.98|10.74|3.54|
|300|Baseline|10|7.73|4.19|8.86|3.47|
|300|ESS|6|13.61|5.94|10.58|3.47|
|300|Paired|10|6.55|4.20|10.45|3.54|

After regenerating the variance runs, logs, reference profiles and diagnostics, run `python3 summarize.py` here to check RMSE, CPU and memory and write `results/runs.csv` and `results/summary.csv`. The local p3 statistic averages four heights from 282.5 to 297.5 cm, not centerline values. Pairing reduced single-run power error but did not consistently improve eigenvalue precision. Do not infer convergence or an equal-accuracy advantage over a full-field solver.
