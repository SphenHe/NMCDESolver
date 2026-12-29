# Two-group control variate: accuracy and serial cost

This is the [planar audit](../WoSt-3D/audit/README.md), not the IAEA-PWR-3D eigenproblem. Eight points include the interface center and an off-axis location. All outer faces have prescribed flux, so the walk uses interior spheres. Generate the audit reference tables and raw data before running the analysis.

```sh
(cd ../WoSt-3D/audit && sh run.sh)
python3 run.py
python3 analyze.py
python3 check.py
```

[walk.cpp](walk.cpp) accepts the interface jump δ, paths per point, seed offset and a control flag. The baseline preserves the interface transition, weights and stopping thresholds. For interior steps with R > 0.01 cm, CV subtracts the sums of `A G` and `C G` from the two terminal values, where `G = −0.26 exp[−0.26(x+10)] Δx`. A and C are entries of the accumulated first column before drawing a direction. The rate approximates `sqrt(0.02+2(π/20)²)` without using reference fluxes. Interior displacements have conditional mean zero; interface projections are excluded. The correction does not remove truncation error or model the full thermal source gradient.

## Measurement

The historical Linux run used g++ 14.2 on an i7-3720QM. Six shuffled repetitions per configuration alternate method order and share seeds within pairs. Each row in `raw.csv` describes one point; process timing covers all eight points and must not be summed over rows. Wall time includes startup and output but not compilation. CPU is user plus system time. `wait4` can include launcher memory, so [check.py](check.py) separately samples VmHWM every 10 ms at δ = 0.3. It can miss the last peak and checks only the first baseline point at 65,536 histories.

Times are medians. Group RMSE pools 48 percentage errors; the combined value weights groups equally. `rms_se_pct` summarizes relative standard errors. `mse_time` is squared combined RMSE times wall seconds, not a time prediction under bias. Current RMSE uses 12 left/right estimates per group and +x second-order differences at 0.5 cm spacing.

|δ (cm)|N|Method|Fast %|Thermal %|Combined %|Wall s|CPU s|Fast current RMSE|Thermal current RMSE|
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
|0.15|1024|Baseline|9.95|11.73|10.88|0.9473|0.9465|0.03403|0.006466|
|0.15|1024|CV|7.905|6.901|7.42|1.009|1.008|0.03965|0.004051|
|0.15|4096|Baseline|6.658|5.452|6.085|3.715|3.713|0.03426|0.002647|
|0.15|4096|CV|4.813|4.996|4.905|4.016|4.015|0.01878|0.00217|
|0.3|1024|Baseline|10.7|10.44|10.57|0.5222|0.5215|0.03773|0.002918|
|0.3|1024|CV|6.899|8.088|7.517|0.5614|0.5607|0.03272|0.004493|
|0.3|4096|Baseline|5.915|6.586|6.259|2.038|2.037|0.02514|0.002714|
|0.3|4096|CV|3.365|3.375|3.37|2.191|2.19|0.01269|0.001416|
|0.6|1024|Baseline|11.45|11.41|11.43|0.2956|0.2949|0.05495|0.006117|
|0.6|1024|CV|8.988|8.771|8.88|0.3173|0.3167|0.02093|0.003317|
|0.6|4096|Baseline|5.462|5.596|5.53|1.148|1.147|0.02254|0.002412|
|0.6|4096|CV|4.234|4.67|4.457|1.26|1.259|0.01998|0.002656|

At 4,096 paths per point and δ = 0.3, CV reduced combined RMSE by 46.2% at 7.5% extra wall time. At δ = 0.6 it was faster but less accurate than CV at 0.3. The smallest jump produced about 27 visits per path, roughly four times the largest jump. Sampled memory was 3,880–3,936 KiB. Six repeats cannot resolve rare large weights. Current errors did not improve uniformly: even the lowest flux-error case had thermal current RMSE 0.001416 against a reference near −0.001555.
