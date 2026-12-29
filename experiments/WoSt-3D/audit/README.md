# Two-group planar-interface audit

Run `sh run.sh` here with g++, Python 3, NumPy and SciPy. This replaces `data.csv`, `comparison.csv`, `current.csv` and `log.txt`.

## Independent reference

The cube spans [−10,10]³ cm. The left and right halves use fuel-2 and reflector coefficients, respectively, with one-way downscatter and no fission feedback. The equations are `−D₁Δu + Σr₁u = 0` and `−D₂Δv + Σa₂v = Σ₁₂u`. The fast flux on the left face is `cos(πy/20) cos(πz/20)`; all other prescribed fluxes vanish. Each group has continuous flux and normal current at x = 0. Dirichlet walls reduce the star domains to interior spheres.

[ref.py](ref.py) removes the common cosine factors and propagates `(u, v, −D₁u′, −D₂v′)` by matrix exponentials. It solves for two left currents that enforce zero right flux. The z-score excludes truncation bias. Second-order one-sided current estimates at x = 0 use samples at ±0.5 and ±1 cm, a common +x normal and covariance from the shared center.

## Random estimator

[test.cpp](test.cpp) evaluates the triangular matrix function `f(R√A)` for `Δφ=Aφ`, with `f(t)=t/sinh(t)` and a divided difference off the diagonal. Equal-probability side selection uses group weights `2Dside/(Dleft+Dright)`. The normal jump δ and a tangential ring of radius √2δ restore the second-order terms. The correction is the inverse of `I+δ²Ā/2`, with each row weighted by its group diffusivities. Steps shrink near walls. Wall and interface tolerances are 1e-6 and 1e-7 cm.

`hits` and `cross` count mean visits and opposite-side jumps per path; an interface start counts as left. The one-step Bessel average checks local truncation, not full-path error. Separately, `python3 balance.py` needs `../IAEA-PWR-3D/2.5_280.bin` and `../IAEA-PWR-3D/2.5_300.bin`. It checks maximum and summed residuals relative to the corresponding sources.
