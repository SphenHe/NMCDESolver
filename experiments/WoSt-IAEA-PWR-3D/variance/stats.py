import numpy as np
import csv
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


def run(mode, t, split="all"):
    names = [
        p.stem
        for p in sorted(Path(".").glob(f"{mode}_{t}_*.log"))
        if (split == "all" or (split == "first") == (int(p.stem.split("_")[-1]) < 1000))
        and len(p.read_text().splitlines()) == 762
    ]
    if not names:
        return
    rows = []
    ts = []
    mem = []
    g = []
    for n in names:
        rows.append(get([n], 40)[0])
        lines = Path(n + ".log").read_text().splitlines()
        ts.append(float(lines[-1].split()[0]))
        mem.append(float(lines[-2].split()[1]) / 1024)
        g.append(np.loadtxt(lines[:-2], delimiter=",").reshape(19, 40, 6))
    a = np.asarray(rows)
    ref = np.loadtxt("Profiles.csv", delimiter=",", skiprows=1)
    ref = ref[ref[:, 0] == t, 2:5]
    g = np.array(g)
    s = np.linalg.norm(a.std(0, ddof=1), axis=0) / np.linalg.norm(a.mean(0), axis=0) * 100
    e = 100 * np.sqrt(((a - ref) ** 2).mean((0, 1)) / (ref**2).mean(0))
    print(
        mode,
        t,
        len(a),
        "SD",
        s.round(2),
        "RMSE",
        e.round(2),
        "mean err",
        err(a.mean(0), ref).round(2),
        "ESS roots",
        g[:, :, -1, 2:5].mean((0, 1)).round(),
        "res",
        round(40 * g[:, :, :, 5].mean(), 2),
        "s",
        round(np.median(ts), 2),
        "MiB",
        max(mem),
    )
    return a, ref, g, np.array(ts), mem, s, e


if __name__ == "__main__":
    for t in [280, 300]:
        for mode in [0, 1, 2]:
            run(mode, t)
