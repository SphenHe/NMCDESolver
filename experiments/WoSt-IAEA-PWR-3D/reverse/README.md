# Reverse-walk baselines and path sharing

Run from this directory with Linux, g++, Python 3 and NumPy. The standalone calculation requires no reference fields.

```sh
g++ -O3 -std=c++17 -march=native solver.cpp -o solver
for t in 280 300; do
  for s in 271 281 291; do
    ./solver "$t" 6144 40 "$s" .05 1 > "V${t}_$s.csv" 2> "V${t}_$s.log"
  done
done
python3 standalone.py
```

This produces `ReverseOnly.csv`. `bash reproduce.sh` reruns historical experiments and overwrites records. [post.py](post.py) needs local FVM profiles; historical cost comparisons also refer to `Metrics.csv`. The [reference solver](ref/core.cpp) generates binary fields via `bash go.sh` in `ref/`.

## Estimator

With group inverses G1 and G2, downscatter S and production F, the thermal operator is `T = G2 S G1 F`. Thermal queries trace back through thermal and then fast propagation; fast queries skip the first thermal segment. The p3 response samples a uniform cross-section and vanishes in the reflector. No known k or full-field solution is loaded.

A positive transverse parabolic and axial sinusoidal guide enters as telescoping ratios. Six batches estimate the fuel-volume mean `Zg` of `T^g f`. The estimator uses `(Zg/Z(g−20))^(1/20)`. Fast and thermal fluxes divide their raw values by `0.135 Zg`. The original pooled analysis averages numerators and denominators before division, unlike averaging individually normalized profiles. Finite populations, ratios and finite generations can introduce bias.

At symmetry planes the ray stops at the nearer visible boundary and resumes in the inward hemisphere. Planar interfaces use diffusivity-weighted directions; virtual collisions handle rate changes. Robin leakage, edges and finite offsets remain approximations. Each group packs four heights and 12 responses. A uniformly selected initial channel contributes an interior event with density proportional to `sinh(k(R-r))/(r sinh(kR))`. Overlapping channels split the contribution by relative density times 12 and share the remaining path. Unshared exits score only the selected channel. Shared response estimates are correlated.

## Historical labels

`V` is the 40-generation shared run; `D` uses 1,280 histories per response; `X` retains the grouped budget without sharing initial scores. `V` and `X` share normalization paths. `R` explores 80 generations; `B` and `C` are small controls; `A` and `p` are earlier prototypes. `ReverseStats.csv` sums CPU and takes maximum per-process RSS for pooled comparisons. `timing.sh` reruns a serial 280 cm case with seed 271. Costs are not generally matched for accuracy. `ReverseProfiles.csv` contains unsmoothed profiles. The reference uses 4×4 samples for p3 versus continuous area sampling here. `MeanPower280_300` averages four heights. A close eigenvalue alone does not show mode convergence.
