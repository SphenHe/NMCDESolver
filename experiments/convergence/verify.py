from pathlib import Path
import numpy as np
import csv
import os

os.chdir(Path(__file__).resolve().parent)
profiles = np.loadtxt("../WoSt-IAEA-PWR-3D/variance/Profiles.csv", delimiter=",", skiprows=1)
rng = np.random.default_rng(4566)
rows = []
runs = []
for tip in [280, 300]:
    ref = profiles[profiles[:, 0] == tip, 2:5]
    scale = np.sqrt((ref**2).mean(0))
    assert ref.shape == (76, 3)
    for m, n in [("drw", 16384), ("mirror", 3072), ("star", 3072)]:
        ys = []
        cpu = []
        wall = []
        rss = []
        ks = []
        for i in range(8):
            p = Path(f"validation/{m}_{tip}_{n}_{i}")
            a = np.loadtxt(p.with_suffix(".csv"), delimiter=",")
            assert a.shape == (936, 3)
            log = p.with_suffix(".log").read_text().splitlines()
            assert len(log) == 762
            cpu.append(float(log[-1].split()[0]))
            wall.append(float(p.with_suffix(".wall").read_text()))
            rss.append(float(log[-2].split()[1]) / 1024)
            z = []
            y = []
            for g in (20, 30, 40):
                b = a[a[:, 1] == g]
                b = b[b[:, 0].argsort()]
                assert np.array_equal(b[:, 0], np.arange(-6, 228))
                z.append(b[:6, 2].mean())
                y.append(b[6:, 2].reshape(76, 3) / z[-1] / [0.135, 0.135, 1])
            ys.append(y)
            ks.append((z[-1] / z[0]) ** 0.05)
        ys = np.array(ys)
        ix = rng.integers(8, size=(10000, 8))
        base = None
        for kind, v in [("G40", ys[:, -1]), ("avg20_30_40", ys.mean(1))]:
            e = 100 * (v - ref) / scale
            sq = (e**2).mean((1, 2))
            rmse = np.sqrt(sq.mean())
            boot = np.sqrt(sq[ix].mean(1))
            lo, hi = np.quantile(boot, [0.025, 0.975])
            channels = np.sqrt((e**2).mean((0, 1)))
            if base is None:
                base = boot
            diff = np.quantile(boot - base, [0.025, 0.975])
            rows.append(
                [
                    tip,
                    m,
                    n,
                    kind,
                    rmse,
                    lo,
                    hi,
                    *channels,
                    np.median(cpu),
                    np.median(wall),
                    max(rss),
                    np.mean(ks),
                    np.std(ks, ddof=1),
                    *diff,
                ]
            )
            for i in range(8):
                runs.append([tip, m, n, kind, i, np.sqrt(sq[i]), ks[i], cpu[i], wall[i], rss[i]])
for f, header, data in [
    (
        "validated",
        "tip method N estimator rmse lo hi fast thermal power cpu_s wall_s rss_MiB k40_mean k40_sd delta_lo delta_hi",
        rows,
    ),
    ("validation_runs", "tip method N estimator rep rmse k40 cpu_s wall_s rss_MiB", runs),
]:
    with open(f + ".csv", "w") as out:
        w = csv.writer(out)
        w.writerow(header.split())
        w.writerows(data)
