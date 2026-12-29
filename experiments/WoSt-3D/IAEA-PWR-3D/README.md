# IAEA-PWR-3D: IAEA 11-A1 finite-volume and local sphere checks

Run `bash run.sh` here with g++, Python 3, NumPy, SciPy and Matplotlib. It replaces local outputs. [core.cpp](core.cpp) takes spacing, tip height and relaxation factor; adding `ref` doubles the axial spacing. The final log line reports k, iterations, maximum unrelaxed correction and CPU seconds. Binary fields are generated locally.

## Global calculation

The first quadrant reflects at x = 0 and y = 0. Other faces use a Robin coefficient of 0.4692. Materials are assigned at cell centers. Fuel spans z = 20–360 cm; p3 covers x,y = 30–50 cm. The cell-centered scheme uses harmonic face coefficients and leakage `1/[l(1/0.4692+l/(2D))]` for cell width l. Red-black relaxation updates the fast and thermal fields. The fuel-volume mean of the fission source updates k; the stopping tolerance for the maximum unrelaxed correction is 2e-7. Both fields are finally divided by k.

Reference: [ANL-7416 Supplement 2](https://corephysics.com/benchmarks/anl7416_benchmark11.pdf), 11-A1-1, Table 1, p. 285. Compare the manual at dz = 2h, not the isotropic dz = h used for the tip comparison. The three matched grids reproduced the printed k values after rounding, with maximum peak-factor discrepancy 0.00066. The nonmonotonic k trend does not make the coarsest grid more accurate. The extrapolated reference is k = 1.02903 and Fp = 2.354.

`grid.csv` reports same-grid reactivity changes in pcm and a symmetry-equivalent peak location. Midplane values average adjacent layers; rows are y and columns x, with NaN outside. Axis values interpolate four neighbors at x = y = 40 cm. Relative power has unit fuel mean and zero reflector value. The historical mean at z = 280–300 cm changed from 0.5001 to 1.1111; the grid change from 5 to 2.5 cm shifted results by about 4%. This is not pointwise convergence.

## Conditional validation

`balls.csv` uses **known** k and interpolated surface fluxes. Centers are at (40,40,z) for z = 100, 190, 265, 290, 315 cm, with radii 5 and 8 cm. Each sphere must stay in one material. The old z = 300 case at tip 300 crossed an interface and is invalid. The corrected calculation uses z = 190. Diagonalization gives scalar means with factors `t/sinh(t)` or `t/sin(t)` for positive or negative eigenvalues. This one-step check is not an independent global solver.

[bench.py](bench.py) warms up twice and alternates independent and antipodal directions for 32 rounds. It compares 32,768 independent directions with 16,384 pairs, counting each pair as one observation. Timing includes sampling, interpolation and mean transformation, not the global solve or quadrature. `fv` is the center interpolant; `low` and `quad` use 128×256 and 256×512 angular quadrature. [stats.py](stats.py) reports equal-weight absolute RMSE. Shared interpolation bias is not removed. `exact.csv` tests analytic exponential and trigonometric modes at eigenvalues ±0.04 over 128 trials. Antipodal pairing helps only when paired observations are negatively correlated.
