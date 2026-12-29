# Single-group fixed-source comparison

Run `sh run.sh` with Linux, g++ and NumPy. `sh summarize.sh` only reprocesses existing samples. Outputs are overwritten. No precomputed solution is loaded.

The local box is [0,10] × [−10,10]² cm, reflecting at x = 0 and zero elsewhere. Solve `−0.4 Δφ + 0.085 φ = 0.02` at (0,0,0), (2.5,2.5,−5) and (7.5,5,2.5). This is not the full IAEA-PWR-3D problem.

| ID | Method | Parameter |
|---|---|---|
|0|Six-neighbor DRW with mirrored reflection and absorption probability κ²h²/(6+κ²h²)|Cell spacing h|
|1|WoS in the evenly extended cube|Wall tolerance|
|2|WoSt with a clipped half-space and probabilistic survival|Wall tolerance|
|3|WoSt retaining survival weights until termination|Wall tolerance|

Here κ² = 0.085/0.4. [The reference](analyze.py) separates `1−φ/(0.02/0.085)` into three opposite-face series. It checks 64 against 128 odd modes per direction and uses discrete eigenvalues for the grid bias. [The sampler](mc.cpp) uses `b/sinh(b)` at a spherical exit and the screened Green radial derivative at a reflecting hit. At the reflecting plane it samples the inward hemisphere.

`raw.csv` uses 8,192 paths per point and 32 repeats. `loose.csv` and `tight.csv` use independent seeds and 64 repeats after a pilot. Job order is shuffled after warm-up. Times are median per-round three-point averages in milliseconds per point, excluding initialization, compilation, I/O and reference evaluation. RMSE pools points and repeats against the continuous solution; `bias_rms` isolates deterministic grid bias.

The historical AMD EPYC 9V74 run gave DRW/WoSt time ratios of 1.16 and 2.52 at absolute targets 0.002 and 0.001. At h = 1.25 cm, grid bias alone was 0.001437. Mirror WoS was faster for this single plane. Neither the budgets nor grid sizes were exhaustively optimized.
