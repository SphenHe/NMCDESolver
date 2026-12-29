# Three-dimensional diffusion benchmarks

Run on Linux or WSL with g++ and Python 3. Each script overwrites its own local outputs.

```sh
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
(cd audit && sh run.sh)
(cd compare3 && sh run.sh)
(cd Q9 && bash run.sh)
(cd audit && python3 balance.py)
```

- [Two-group audit](audit/README.md): a planar interface and Dirichlet walls, with an independent matrix-exponential solution. The historical maximum relative flux error across 48 entries was about 3.63%; differenced currents remained noisy.
- [Single-group comparison](compare3/README.md): discrete walks, mirror WoS, WoSt and survival weighting. This is not a two-group eigenvalue benchmark.
- [IAEA-PWR-3D](IAEA-PWR-3D/README.md): a full finite-volume solve and a conditional sphere check that uses the resulting field. Only the final balance check depends on the IAEA-PWR-3D binary fields.

These tests do not establish joint accuracy for arbitrary curved interfaces and mixed boundaries.
