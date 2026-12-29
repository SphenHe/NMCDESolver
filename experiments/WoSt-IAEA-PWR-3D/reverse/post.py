import numpy as np
import csv
import matplotlib.pyplot as plt
from pathlib import Path


def read(name, g):
    x = np.loadtxt(name + ".csv", delimiter=",")

    def unpack(gen):
        a = np.zeros(234)
        v = x[x[:, 1] == gen]
        a[v[:, 0].astype(int)] = v[:, 2]
        return a[:228].reshape(-1, 3), a[228:].mean()

    y, h = unpack(g)
    p = unpack(g - 20)[1]
    return y, h, p


def err(a, b):
    return np.linalg.norm(a - b, axis=0) / np.linalg.norm(b, axis=0) * 100


def cost(f):
    a = Path(f + ".log").read_text().split()
    return float(a[3]), int(a[1]) / 1024


def get(names, g):
    r = [read(x, g) for x in names]
    a, h, p = (np.mean(x, axis=0) for x in zip(*r))
    a[:, :2] /= 0.135
    return a / h, (h / p) ** 0.05


fig, axes = plt.subplots(2, 3, figsize=(13, 6.6), sharex=True)
out = open("ReverseProfiles.csv", "w")
o = csv.writer(out)
o.writerow("tip method z fast thermal p3".split())
s = open("ReverseStats.csv", "w")
w = csv.writer(s)
w.writerow("tip method G k CPU_s RSS_MiB Fast_pct Thermal_pct Power_pct MeanPower280_300".split())
for row, t in enumerate([280, 300]):
    ref = np.loadtxt("Profiles.csv", delimiter=",", skiprows=1)
    ref = ref[ref[:, 0] == t]
    z = ref[:, 1]
    f = ref[:, 2:5]
    main = [f"R{t}_{seed}" for seed in [71, 81, 91]]
    curves = {"FVM2.5": f, "FVM5": ref[:, 5:8]}
    groups = [
        ("separate", [f"B{t}"]),
        ("small", [f"C{t}"]),
        *[(n, [n]) for n in main],
        ("pooled", main),
    ]
    for code in ["D", "X", "V"]:
        batch = [f"{code}{t}_{seed}" for seed in [271, 281, 291]]
        groups += [(n, [n]) for n in batch] + [(code, batch)]
    for name, files in groups:
        last = 40 if name[0] in "DXV" else 80
        if not all(Path(n + ".log").exists() and Path(n + ".log").stat().st_size for n in files):
            continue
        cpu, rss = zip(*map(cost, files))
        for g in range(40, last + 1, 20):
            y, k = get(files, g)
            e = err(y, f)
            v = y[56:60, 2].mean()
            w.writerow([t, name, g, k, sum(cpu) if g == last else "", max(rss), *e, v])
            if name in ["D", "X", "V", "pooled"]:
                print(
                    t,
                    name,
                    g,
                    round(k, 6),
                    round(sum(cpu), 2),
                    round(max(rss), 2),
                    e.round(2),
                    round(v, 4),
                )
            if g == last:
                curves[name] = y
    for name, y in curves.items():
        for zz, a in zip(z, y):
            o.writerow([t, name, zz, *a])
    for j, ax in enumerate(axes[row]):
        ax.axvspan(280, 300, color="#eef0f4")
        ax.plot(z, f[:, j], color="#152f55", label="FVM 2.5 cm", lw=1.9)
        ax.plot(z, ref[:, 5 + j], color="#788391", ls="--", label="FVM 5 cm", lw=1.2)
        ax.plot(
            z,
            curves["V"][:, j],
            color="#bb4819",
            marker="o",
            ms=2.8,
            lw=1.1,
            label="Reverse, 40 cycles",
        )
        ax.grid(alpha=0.17)
        if row == 0:
            ax.set_title(["Fast flux (40, 40)", "Thermal flux (40, 40)", "p3 relative power"][j])
        if row:
            ax.set_xlabel("z (cm)")
    axes[row, 0].set_ylabel(f"Tip {t} cm")
axes[0, 0].legend(fontsize=7)
fig.tight_layout()
fig.savefig("Reverse.png", dpi=160)
