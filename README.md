# NMCDESolver

NMCDESolver estimates the effective multiplication factor, axial fluxes and relative assembly power for the **IAEA-PWR-3D** (IAEA 11-A1), a three-dimensional, two-group pressurized water reactor diffusion benchmark. It supports two rod-tip positions (280 and 300 cm). It is not a general geometry reader or a neutron transport code.

## Quick start

Use Linux, Python 3.9+ and g++ with C++17 support. Run from this directory. The solver and regression tests need only the Python standard library and compiler; no precomputed fields or downloaded data are required.

```sh
python3 main.py --list-solvers
python3 main.py --solver wost --tip 280 --histories 3072 --seed 271
python3 main.py --solver wos --tip 300
python3 main.py --solver drw --tip 280
python3 -m unittest discover -s tests -v
```

[The CLI](main.py) compiles the selected backend with g++ into `build/cli/` on first use and rebuilds it when its sources or headers change. Names are case-insensitive. All three use the same [geometry](src/Geometry.cpp) and [reverse iteration](src/Iteration.cpp).

| Option | Backend | How it handles the domain |
|---|---|---|
| `wost` (default) | [WoStSolver](src/WoStSolver.cpp) | Clip a ray at the first reflecting plane and restart there |
| `wos` | [WoSSolver](src/WoSSolver.cpp) | Mirror the full step across the symmetry planes |
| `drw` | [DRWSolver](src/DRWSolver.cpp) | Six-neighbor walks on 5 cm cells, without continuous-event pairing |

The default case uses a 280 cm tip, 3,072 initial histories **per group** and seed 271. The driver runs 40 generations. Continuous backends use a 0.05 cm interface tolerance. Six global batches estimate fuel-volume averages `Zg`; 19 detector groups estimate 228 responses. The eigenvalue estimate is `(Z40/Z20)^(1/20)`. The algorithm samples global integrals even though it does not store a full flux field.

## IAEA-PWR-3D input files

Without `--input`, the CLI reads [IAEA-PWR-3D_280.json](input/IAEA-PWR-3D_280.json). For the other rod position, use [IAEA-PWR-3D_300.json](input/IAEA-PWR-3D_300.json). Copy either file to define a run. All five keys are required; duplicate or unknown keys are rejected.

| JSON key | Accepted values | CLI override |
|---|---|---|
| `case` | `"IAEA-PWR-3D"` | Fixed benchmark |
| `tip_cm` | 280 or 300 | `--tip` |
| `solver` | `"wost"`, `"wos"`, `"drw"` or the full backend name | `--solver` |
| `histories` | Integer from 1 to 2147483647 per group | `--histories` |
| `seed` | Integer from 0 to 9223372036854775807 | `--seed` |

Older snapshots with `"case": "Q9"` remain readable. New snapshots and summaries always use `IAEA-PWR-3D`.

The CLI validates the file first, then applies explicit overrides. The output directory is never part of the input. For example, run from the repository root and replay using the saved settings:

```sh
python3 main.py --input input/IAEA-PWR-3D_300.json --solver wos --seed 0 --output output/example
python3 main.py --input output/example/input.json --output output/replay
```

The JSON describes a run, not a new physical model. [IAEAPWR3D.cpp](src/IAEAPWR3D.cpp) defines the fuel sampling, detector locations and guiding function. Geometry, material coefficients and the 40-generation schedule remain fixed. The standalone binaries still use positional arguments.

## Standalone C++ build

To build all three executables without Python, use [CMake](CMakeLists.txt) 3.16+ with Make or Ninja:

```sh
cmake -S . -B build/native -DCMAKE_BUILD_TYPE=Release
cmake --build build/native --parallel
build/native/WoStSolver 280 768 40 43568
```

The arguments are tip height, histories per group, generations (40) and seed. The executable writes raw CSV to stdout and diagnostics to stderr. Use the Python CLI for normalized profiles and JSON summaries. Its build cache is separate from the CMake build.

## Output and tests

Each run prints a fresh directory under `output/<backend>/`. Use `--output PATH` to supply a new directory. Existing directories are never overwritten.

| File | Contents |
|---|---|
| `input.json` | Effective input after CLI overrides, ready for replay |
| `summary.json` | Case, seed, budget, eigenvalue, wall and CPU seconds, peak resident memory in MiB. Compilation is excluded. |
| `profiles.csv` | Generation 40 fast flux, thermal flux and relative p3 power at 76 heights |
| `raw.csv` | Unnormalized responses at generations 10, 20, 30 and 40 |
| `run.log` | Resampling and resource diagnostics |

[Regression tests](tests/test_solvers.py) build three legacy baselines in a temporary directory and compare 936 records per backend byte for byte (280 cm, 768 histories per group, seed 43568). This checks consistency, not physical accuracy or convergence. Compiler and library differences may change floating-point results.

## Research and reproducibility

Start with the [experiment guide](experiments/README.md) or the [convergence study](experiments/convergence/README.md). Generated data, figures, binaries and local reference tables are excluded by [.gitignore](.gitignore). Historical reports describe prior runs, not bundled data. Some historical analyses need external finite-volume profiles in addition to the listed Python packages. Do not run batch scripts over results you want to keep.

## Reading the code

1. Start at `main()` in [main.py](main.py). It selects a backend, builds it if necessary, runs it in a fresh output directory and normalizes the resulting records.
2. [main.cpp](src/main.cpp) parses the backend arguments and calls `solve()` in [Iteration.cpp](src/Iteration.cpp). In `run_batch()`, the first generation starts from `initialize_global()` or `launch_detector()`. Later generations call `propagate()` on resampled endpoints.
3. `Population` owns the current particles and cumulative weights. It normalizes scores, writes checkpoints and diagnostics, and resamples for the next generation. Changing the order of random draws can break seeded comparisons even if the distribution stays the same.

4. Each executable links one implementation of [the walk interface](include/Solver.hpp). WoS and WoSt share [sphere sampling and interface handling](src/Sphere.cpp), but each computes its own endpoint. See [Material.hpp](include/Material.hpp) for coefficients and [Random.cpp](src/Random.cpp) for radial sampling.

Use `clang-format` with the project style for C++, `ruff format` for Python and `shfmt -ln bash -i 4` for shell scripts. Format source files only, not generated copies under the experiment directories.
