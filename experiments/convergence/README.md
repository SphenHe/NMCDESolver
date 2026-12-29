# Convergence and cost at a common error threshold

The historical study has two parts: a single-group problem with an analytical reference and a two-group IAEA-PWR-3D comparison against a 2.5 cm finite-volume solution. The latter is a numerical reference, not ground truth. Results below document prior runs; output files are not distributed with the source.

## Estimators and timing

In [the original program](../WoSt-IAEA-PWR-3D/variance/pair.cpp), IDs −6 through −1 sample the fuel-volume mean `Zg` of `T^g f`. If the dominant mode prevails, `Zg ≈ C k^g`, so the code estimates k from `(Z40/Z20)^(1/20)`. Nonnegative IDs cover 76 heights and three channels. Each generation uses its own normalization, with an additional 0.135 divisor for fluxes. Adjacent generations are correlated. The procedure samples global integrals rather than inferring k from one local measurement.

On an i7-3720QM, four single-threaded jobs ran concurrently in shuffled order, compiled with g++ `-O3 -march=native -std=c++17`. CPU covers six global batches and 19 detector groups. Wall time excludes queuing, compilation and Python analysis. Peak RSS is the process VmHWM. N is initial histories per group. For each channel divide the sum of squared differences by the sum of squared reference values over 76 heights. Average these ratios across channels and runs, take the square root and multiply by 100. This excludes k and is not a pointwise upper bound. `sd` uses the reference norm, unlike the earlier variance study. `mean_error` still contains sampling noise.

- **WoSt:** paired reverse estimator with additional generation 10 and 30 checkpoints.
- **Mirror WoS:** disables Neumann ray clipping and uses symmetry. Interface handling, sharing and pairing are unchanged.
- **DRW:** six neighbors on 5 cm cells with harmonic internal faces, reflecting self-loops, Robin leakage and removal as in the [FVM rows](../WoSt-IAEA-PWR-3D/reverse/ref/core.cpp). Centerline queries select one of four neighbors; p3 samples uniformly. No continuous-event pairing or density sharing. The grid and implementation were not exhaustively optimized.

## Budget and generation sweep

Two tips × three methods × four budgets × six repeats = 144 runs. Generation 10, 20, 30 and 40 checkpoints share a trajectory and are not timed separately. Slopes are four-point log-log fits, not asymptotic proofs.

|Tip (cm)|Method|768|1536|3072|6144|RMSE slope|
|---|---|---:|---:|---:|---:|---:|
|280|WoSt|12.31|9.75|8.65|7.77|−0.217|
|280|Mirror WoS|16.10|10.08|8.26|7.00|−0.389|
|280|DRW|30.66|21.44|15.72|12.11|−0.447|
|300|WoSt|16.44|10.07|6.94|6.17|−0.478|
|300|Mirror WoS|12.95|9.24|7.64|6.20|−0.346|
|300|DRW|28.58|22.01|16.38|10.93|−0.459|

At N = 6,144 the WoSt errors at the four checkpoints were 9.61/8.28/7.65/7.77% and 6.81/6.08/5.96/6.17%. At 280 cm, mean-profile error fell from 9.30% to 5.69% while sample deviation rose from 2.65% to 5.79%. The last generation need not have the lowest total error. Neither infinite-generation nor interface-tolerance convergence was established.

## Independent confirmation

The first three repeats selected the fastest qualifying budget; the last three tested it. For a 10% target both initial WoSt choices at 1,536 failed validation, and DRW had no eligible budget. The following budgets were then fixed for eight new seeds per case, 48 runs total. Intervals are 95% percentile estimates from 10,000 whole-run bootstrap draws, excluding reference discretization uncertainty. This compares a shared threshold, not minimum cost.

|Tip (cm)|Method|N|Combined RMSE % (interval)|Power %|Median CPU s|Peak MiB|
|---|---|---:|---|---:|---:|---:|
|280|DRW|16384|8.71 (8.34–9.15)|8.72|13.59|8.07|
|280|Mirror WoS|3072|8.45 (7.67–9.27)|8.64|3.64|4.75|
|280|WoSt|3072|8.39 (7.51–9.36)|8.92|3.74|4.75|
|300|DRW|16384|7.98 (7.68–8.25)|7.85|13.67|8.07|
|300|Mirror WoS|3072|7.40 (6.86–7.95)|8.04|3.62|4.75|
|300|WoSt|3072|7.49 (7.04–7.96)|8.34|3.72|4.75|

DRW often cost less at fixed N but required more histories here. The speed ratios compare complete implementations, not clipping alone. Mirror WoS was slightly faster than WoSt; DRW had lower power-only error in the confirmation runs. These comparisons do not extend to arbitrary geometries or full fields.

A post hoc average of separately normalized generation 20, 30 and 40 profiles changed WoSt error from 8.39% to 8.36% at 280 cm and 7.49% to 6.50% at 300 cm. Paired bootstrap changes were [−0.30,+0.28] and [−1.22,−0.77] percentage points. Power at 300 cm changed from 8.34% to 7.08%. The averaging did not change k or determine qualification.

## Fixed-source cross-check

The [three-point problem](../WoSt-3D/compare3/README.md) uses absolute RMSE. Seven budgets from 256 to 16,384 used 32 pilot and 64 test rounds. Slopes were −0.490 for WoSt, −0.473 for mirror WoS and −0.309/−0.466 for DRW at 1.25/0.625 cm. Coarse DRW sample deviation still scaled near −0.51. At an absolute target of 0.001, 128 fresh rounds and 5,000 bootstrap resamples put all four upper bounds below target. Median milliseconds per point were 12.48 (DRW), 7.20 (mirror), 7.37 (WoSt) and 7.17 (weighted). Small timing differences do not establish a stable ranking.

## Reproduction

Use Linux, g++, Python 3 and NumPy from a scratch copy of this directory with the parent layout intact. IAEA-PWR-3D statistics require a local `../WoSt-IAEA-PWR-3D/variance/Profiles.csv` with the reference profiles. The fixed-source study does not.

[qrun.py](qrun.py) compiles [the legacy baseline](../WoSt-IAEA-PWR-3D/variance/pair.cpp) three times. The default walk uses ray clipping; `REFERENCE_MIRROR` and `REFERENCE_DRW` select the other two walks. `CHECKPOINT_INTERVAL=10` enables all four checkpoints without changing the standalone default of 20. Use `--build-only DIR` to skip the sweep.

```sh
g++ -O3 -march=native -std=c++17 sweep.cpp -o sweep && ./sweep > fixed.csv
g++ -O3 -march=native -std=c++17 confirm.cpp -o confirm && ./confirm > confirm.csv
python3 qrun.py
python3 validate.py
# Recompute statistics from local records
python3 fixed.py
python3 confirm.py
python3 qstats.py
python3 verify.py
```
