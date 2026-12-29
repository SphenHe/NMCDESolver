import csv
import os
import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "WoSt-3D/compare3"))
from analyze import reference_values

os.chdir(ROOT)
ref = reference_values()
a = np.loadtxt("confirm.csv", delimiter=",", skiprows=1)
assert a.shape == (1536, 7)
rng = np.random.default_rng(8295)
with open("confirmed.csv", "w") as f:
    w = csv.writer(f)
    w.writerow("method N absolute_RMSE lo hi median_ms".split())
    for m in range(4):
        b = a[a[:, 0] == m].reshape(128, 3, 7)
        assert np.all(b[:, :, 4] == np.arange(3))
        err = ((b[:, :, 5] - ref) ** 2).mean(1)
        lo, hi = np.quantile(np.sqrt(rng.choice(err, (5000, 128)).mean(1)), [0.025, 0.975])
        w.writerow(
            [
                ["DRW", "WoS", "WoSt", "weighted"][m],
                int(b[0, 0, 2]),
                np.sqrt(err.mean()),
                lo,
                hi,
                np.median(b[:, :, 6].mean(1)),
            ]
        )
