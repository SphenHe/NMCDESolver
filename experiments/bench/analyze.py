import csv
import math
import os
from collections import defaultdict
from statistics import mean, median
from pathlib import Path

os.chdir(Path(__file__).resolve().parent)


def read(name):
    with open(name) as f:
        for r in csv.DictReader(f):
            yield {k: float(v) for k, v in r.items()}


ref = {(r["x"], int(r["group"])): r["ref"] for r in read("../WoSt-3D/audit/comparison.csv")}
exact = {int(r["group"]): r["exact"] for r in read("../WoSt-3D/audit/current.csv")}
data = defaultdict(list)
pairs = defaultdict(list)
for r in read("raw.csv"):
    data[r["delta"], int(r["N"]), int(r["cv"])].append(r)
    pairs[r["seed"]].append((r["hits"], r["cross"], r["x"]))
assert (
    len(data) == 12
    and len(pairs) == 288
    and all(len(v) == 2 and v[0] == v[1] for v in pairs.values())
)


def rms(values):
    return math.sqrt(mean(x * x for x in values))


with open("summary.csv", "w") as f:
    w = csv.writer(f)
    w.writerow(
        "delta N cv wall_s cpu_s hits_per_path fast_pct thermal_pct pooled_pct rms_se_pct mse_time J1_absRMSE J2_absRMSE".split()
    )
    for key, rows in sorted(data.items()):
        assert len(rows) == 48
        wall = median(r["wall"] for r in rows)
        cpu = median(r["cpu"] for r in rows)
        errors = []
        se = []
        curr = []
        for g, dl, dr in [(1, 1.5, 2), (2, 0.4, 0.3)]:
            err = []
            je = []
            for r in rows:
                target = ref[r["x"], g]
                err.append(100 * (r[f"mean{g}"] / target - 1))
                se.append(100 * r[f"se{g}"] / target)
            errors.append(rms(err))
            for rep in range(6):
                u = {r["x"]: r[f"mean{g}"] for r in rows if r["rep"] == rep}
                assert len(u) == 8
                jl = -dl * (3 * u[0] - 4 * u[-0.5] + u[-1])
                jr = -dr * (-3 * u[0] + 4 * u[0.5] - u[1])
                je.extend([jl - exact[g], jr - exact[g]])
            curr.append(rms(je))
        pooled = rms(errors)
        w.writerow(
            [
                *key,
                *[
                    f"{v:.6g}"
                    for v in [
                        wall,
                        cpu,
                        mean(r["hits"] for r in rows),
                        *errors,
                        pooled,
                        rms(se),
                        pooled**2 * wall,
                        *curr,
                    ]
                ],
            ]
        )
