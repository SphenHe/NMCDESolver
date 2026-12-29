import numpy as np
from pathlib import Path


def read(name, g):
    x = np.loadtxt(name, delimiter=",")
    a = np.zeros(229)
    v = x[x[:, 1] == g]
    a[v[:, 0].astype(int)] = v[:, 2]
    y = a[:-1].reshape(-1, 3) / a[-1]
    y[:, :2] /= 0.135
    return y, a[-1]


def err(a, b):
    return np.linalg.norm(a - b, axis=0) / np.linalg.norm(b, axis=0) * 100


if __name__ == "__main__":
    for t in [280, 300]:
        ref = np.loadtxt("../independent/Profiles.csv", delimiter=",", skiprows=1)
        ref = ref[ref[:, 0] == t, 2:5]
        for g in range(20, 121, 20):
            r = [read(f"A{t}_{s}.csv", g) for s in [11, 31]]
            y = np.average([a for a, b in r], weights=[b for a, b in r], axis=0)
            print(t, g, np.round(err(y, ref), 2), np.round(y.max(0), 2))
