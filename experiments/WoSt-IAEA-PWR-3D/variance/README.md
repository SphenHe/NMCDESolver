# Resampling and conditional pairing

From this directory, compile and run one case without reference data:

```sh
g++ -O3 -std=c++17 -march=native pair.cpp -o pair
./pair 280 6144 40 271 .05 1 2 > single.csv 2> single.log
```

See [batch instructions](../README.md) for all 52 runs. The postprocessors use NumPy, Matplotlib and a local `Profiles.csv` with tip, height, fast flux, thermal flux and p3 power in the first five columns. The historical design uses 40 generations, 6,144 histories per group, a 0.05 cm interface tolerance and four heights per 12-response group.

## Methods

- **0 — baseline:** [var.cpp](var.cpp) resamples systematically every generation.
- **1 — ESS:** the same program resamples below 0.65N. Otherwise it propagates normalized weights without replacing dead paths. Equal initial counts do not guarantee equal work.
- **2 — pairing:** [pair.cpp](pair.cpp) keeps per-generation resampling. A 20 cm spatial bucket finds nearby fast-group interior events, not flux values. For origins a,b and unordered endpoints x,y, the exchange probability is `qa(y)qb(x)/(qa(x)qb(y)+qa(y)qb(x))`. Conditional averaging mixes response weights without moving endpoints or smoothing output. This controls one-step noise, not necessarily total variance.

## Records and interpretation

`method_tip_seed.csv` contains response ID, generation and raw estimate. Negative IDs mark the six normalization batches. The first 760 log lines hold group start, generation, weight ESS, distinct ancestor count, ancestor ESS and a resampling flag. The final two lines report peak RSS, CPU seconds and path counts. After pairing, an ancestor label no longer represents every contributing ancestor.

`first` uses seeds 271 through 321 in steps of ten. `check` uses 1107–1110 for methods 0 and 2. `all` combines them. `diagnostics.csv` reports the norm of pointwise sample deviations divided by the mean-profile norm, single-run RMSE normalized by FVM RMS, error of the mean normalized curve, and RMS of adjacent error differences normalized by FVM RMS. Roughness includes spatial bias. `pointwise.csv` contains means and deviations. CPU is the median single-process time and RSS the maximum; concurrent loads varied. Neither eigenmode nor tolerance convergence follows from these statistics.
