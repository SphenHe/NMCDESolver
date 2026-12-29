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


# Only reverse histories are read here.
with open("ReverseOnly.csv", "w") as stream:
    w = csv.writer(stream)
    w.writerow("tip k z fast thermal p3".split())
    for t in [280, 300]:
        y, k = get([f"V{t}_{s}" for s in (271, 281, 291)], 40)
        for i, row in enumerate(y):
            w.writerow([t, k, 2.5 + 5 * i, *row])
