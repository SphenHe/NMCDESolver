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
raw = np.loadtxt("fixed.csv", delimiter=",", skiprows=1)
assert len(raw) == 10080
rng = np.random.default_rng(44)
curves = []
targets = []
slopes = []
for m, h, name in [
    (0, 1.25, "DRW1.25"),
    (0, 0.625, "DRW0.625"),
    (1, 1e-5, "WoS"),
    (2, 1e-5, "WoSt"),
    (3, 1e-5, "weighted"),
]:
    d = raw[(raw[:, 0] == m) & (raw[:, 1] == h)]
    rows = []
    for n in np.unique(d[:, 2]):
        a = d[d[:, 2] == n].reshape(96, 3, 7)
        assert np.all(a[:, :, 4] == np.arange(3)) and np.all(a[:, :, 3] == np.arange(96)[:, None])
        err = ((a[:, :, 5] - ref) ** 2).mean(1)
        test = err[32:]
        ms = a[:, :, 6].mean(1)
        lo, hi = np.quantile(np.sqrt(rng.choice(test, (3000, 64)).mean(1)), [0.025, 0.975])
        sd = np.sqrt(a[32:, :, 5].var(0, ddof=1).mean())
        row = [
            name,
            int(n),
            np.sqrt(err[:32].mean()),
            np.median(ms[:32]),
            np.sqrt(test.mean()),
            lo,
            hi,
            np.median(ms[32:]),
            sd,
        ]
        rows.append(row)
        curves.append(row)
    for target in [0.003, 0.002, 0.001]:
        valid = [r for r in rows if r[2] <= target]
        if valid:
            b = min(valid, key=lambda r: r[3])
            targets.append([target, *b, b[4] <= target, b[6] <= target])
            print(
                target, name, b[1], round(b[4], 6), round(b[7], 4), b[4] <= target, b[6] <= target
            )
        else:
            print(target, name, "no pilot")
    x = np.log([r[1] for r in rows])
    slopes.append([name, *[np.polyfit(x, np.log([r[i] for r in rows]), 1)[0] for i in (4, 8, 7)]])
print(slopes)
header = "method N pilot_rmse pilot_ms test_rmse lo hi test_ms sd"
for f, head, data in [
    ("fixed_curve", header, curves),
    ("fixed_targets", "target " + header + " pass upper_pass", targets),
    ("fixed_slopes", "method rmse sd time", slopes),
]:
    with open(f + ".csv", "w") as out:
        w = csv.writer(out)
        w.writerow(head.split())
        w.writerows(data)
