# Reverse IAEA-PWR-3D experiments

For a single supported case use the [project CLI](../../README.md). This directory preserves the experimental implementations and batch commands. The solver does not read finite-volume fluxes. Historical error analysis and plotting **do** require separately supplied `Profiles.csv` tables in the relevant working directories. They are not included in a source checkout.

## Run a case

On Linux or WSL with g++ and Python 3, run from this directory:

```sh
python3 -m pip install -r requirements.txt
bash build.sh
./variance/pair 280 6144 40 271 0.05 1 2 > example.csv 2> example.log
PYTHONPATH=variance python3 - <<'PY'
from stats import get
import numpy as np
y, k = get(['example'], 40)
print('k_eff', k)
np.savetxt('example_profiles.csv', np.c_[np.arange(2.5,380,5), y], delimiter=',', header='z_cm,fast,thermal,p3', comments='')
PY
```

Arguments are tip height, histories per group, generations, seed, interface tolerance, grouping flag and method ID. Raw estimates are not normalized.

## Batch workflow

```sh
(cd variance && bash run.sh && bash pairs.sh && bash verify.sh)
# Only after providing reference profiles and generating the raw runs:
bash redraw.sh
```

The [variance study](variance/README.md) runs 52 cases. Six common seeds compare baseline, ESS and pairing; four additional seeds check baseline and pairing. `Q9-Curves.csv` and the curve figures use the first six. The ten-seed paired standard deviations ranged from 4.26% to 5.43%, with power at 5.43% and 5.35%. ESS produced spikes. Parallel batches use more memory than a single process.

The [earlier reverse study](reverse/README.md) includes ablations, serial timing and a finite-volume source. Run `bash go.sh` in `reverse/ref` to regenerate large binary fields, not the complete plotting tables. The 2.5 cm FVM is a numerical reference. Finite-generation bias, projected interfaces, approximate Robin leakage and corner handling remain limitations. No general curved-geometry claim is made.
