from pathlib import Path
import numpy as np
import csv
import os

os.chdir(Path(__file__).resolve().parent)
profiles = np.loadtxt("../WoSt-IAEA-PWR-3D/variance/Profiles.csv", delimiter=",", skiprows=1)


def rms(x):
    return np.sqrt(np.mean(np.square(x)))


def save(name, head, rows):
    with open(name + ".csv", "w") as f:
        w = csv.writer(f)
        w.writerow(head.split())
        w.writerows(rows)


rows = []
slopes = []
targets = []
means = []
individual = []
nr = 6
for tip in (280, 300):
    ref = profiles[profiles[:, 0] == tip, 2:5]
    assert ref.shape == (76, 3)
    scale = np.sqrt(np.mean(ref**2, axis=0))
    rk = {280: 1.028894982357505, 300: 1.0292553847332813}[tip]
    for method in ("star", "mirror", "drw"):
        curve = []
        timing = []
        for n in (768, 1536, 3072, 6144):
            Y = []
            cost = []
            K = []
            for i in range(nr):
                p = Path(f"q/{method}_{tip}_{n}_{i}")
                log = p.with_suffix(".log").read_text().splitlines()
                assert len(log) == 762
                cost.append(
                    [
                        float(log[-1].split()[0]),
                        float(p.with_suffix(".wall").read_text()),
                        float(log[-2].split()[1]) / 1024,
                    ]
                )
                a = np.loadtxt(p.with_suffix(".csv"), delimiter=",")
                assert a.shape == (936, 3)
                y = []
                zs = []
                for g in (10, 20, 30, 40):
                    b = a[a[:, 1] == g]
                    b = b[b[:, 0].argsort()]
                    assert np.array_equal(b[:, 0], np.arange(-6, 228))
                    z = b[:6, 2].mean()
                    zs.append(z)
                    y.append(b[6:, 2].reshape(76, 3) / z / [0.135, 0.135, 1])
                Y.append(y)
                K.append((zs[-1] / zs[1]) ** 0.05)
            Y = np.array(Y)
            cost = np.array(cost)
            assert np.isfinite(Y).all()
            cpu, wall = np.median(cost[:, :2], axis=0)
            rss = cost[:, 2].max()
            for idx, g in enumerate((10, 20, 30, 40)):
                y = Y[:, idx]
                e = (y - ref) / scale * 100
                err = np.sqrt((e**2).mean(1))
                std = np.sqrt(e.var(0, ddof=1).mean(0))
                bias = np.sqrt((e.mean(0) ** 2).mean(0))
                rmse = np.sqrt((err**2).mean(0))
                rows.append(
                    [
                        tip,
                        method,
                        n,
                        g,
                        *rmse,
                        *std,
                        *bias,
                        rms(err),
                        rms(std),
                        rms(bias),
                        *(
                            [cpu, wall, rss, np.mean(K), np.std(K, ddof=1), 1e5 * (np.mean(K) - rk)]
                            if g == 40
                            else [""] * 6
                        ),
                    ]
                )
                if g == 40:
                    curve.append([n, rms(err), rms(std), cpu])
                    timing.append(
                        [
                            n,
                            rms(err[:3]),
                            np.median(cost[:3, 0]),
                            rms(err[3:]),
                            np.median(cost[3:, 0]),
                            rms(err),
                        ]
                    )
                    for i in range(nr):
                        individual.append([tip, method, n, i, *err[i], rms(err[i]), K[i], *cost[i]])
                    for j in range(76):
                        means.append(
                            [
                                tip,
                                method,
                                n,
                                2.5 + 5 * j,
                                *ref[j],
                                *y[:, j].mean(0),
                                *y[:, j].std(0, ddof=1),
                            ]
                        )
            assert abs(rms(err) ** 2 - rms(bias) ** 2 - (nr - 1) / nr * rms(std) ** 2) < 1e-7
        x = np.log(np.asarray(curve))
        slopes.append([tip, method, *[np.polyfit(x[:, 0], c, 1)[0] for c in x.T[1:]]])
        for target in (20, 15, 10, 8, 6):
            eligible = [row for row in timing if row[1] <= target]
            if eligible:
                b = min(eligible, key=lambda x: x[2])
                targets.append([tip, method, target, *b, "pass" if b[3] <= target else "fail"])
            else:
                targets.append([tip, method, target, *[""] * 6, "not reached"])
save(
    "qcurve",
    "tip method N generation fast thermal power sd_fast sd_thermal sd_power mean_fast mean_thermal mean_power combined sd mean_error cpu_s wall_s peak_MiB k_mean k_sd dk_1e5",
    rows,
)
save("qslopes", "tip method rmse sd cpu", slopes)
save(
    "qtargets", "tip method target N pilot_pct pilot_cpu test_pct test_cpu all_pct status", targets
)
save("qruns", "tip method N rep fast thermal power combined k cpu wall rss", individual)
save(
    "qprofiles",
    "tip method N z ref_fast ref_thermal ref_power fast thermal power sd_fast sd_thermal sd_power",
    means,
)
print(len(individual), "runs checked")
