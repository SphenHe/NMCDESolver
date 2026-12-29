import numpy as np
import csv
from scipy.linalg import expm


def transfer(i, x):
    D = np.diag(([1.5, 0.4], [2.0, 0.3])[i])
    H = np.array(([[0.03, 0], [-0.02, 0.085]], [[0.04, 0], [-0.04, 0.01]])[i])
    K = np.zeros((4, 4))
    K[:2, 2:] = -np.linalg.inv(D)
    K[2:, :2] = -H - 2 * (np.pi / 20) ** 2 * D
    return expm(x * K)


T = transfer(1, 10) @ transfer(0, 10)
v = np.r_[1.0, 0.0, np.linalg.solve(T[:2, 2:], -T[:2, 0])]
c = transfer(0, 10) @ v
print("interface", c)
d = np.genfromtxt("data.csv", delimiter=",", names=True)
with open("comparison.csv", "w") as f:
    o = csv.writer(f)
    o.writerow("delta x y z group ref estimate se relerr zscore".split())
    for r in d:
        x, y, z = r["x"], r["y"], r["z"]
        exact = (transfer(int(x > 0), x) @ c) * np.cos(np.pi * y / 20) * np.cos(np.pi * z / 20)
        for g in (1, 2):
            e = exact[g - 1]
            m = r["mean" + str(g)]
            s = r["se" + str(g)]
            o.writerow([r["delta"], x, y, z, g, e, m, s, m / e - 1, (m - e) / s])
for step in np.unique(d["delta"]):
    a = np.loadtxt("comparison.csv", delimiter=",", skiprows=1)
    a = a[a[:, 0] == step]
    print(step, len(a), np.max(abs(a[:, -2])), np.max(abs(a[:, -1])), sum(abs(a[:, -1]) <= 1.96))
    for g in (1, 2):
        t = a[a[:, 4] == g]
        print("bias", g, np.mean(t[:, -2]))
        if len(t) < 7:
            continue
        for side, D in [(-1, [1.5, 0.4]), (1, [2, 0.3])]:
            b = np.array([t[t[:, 1] == side * x][0] for x in [0, 0.5, 1]])
            w = -side * D[g - 1] * np.array([-3, 4, -1])
            print("J", w @ b[:, 6], np.linalg.norm(w * b[:, 7]), "exact stencil", w @ b[:, 5])
from scipy.special import j0

# Outside a boundary strip, a full tangential ring obeys this local identity up to truncation
for h in [0.6, 0.3, 0.15, 0.075]:
    M = np.array([[0.07 / 3.5, 0], [-0.06 / 0.7, 0.095 / 0.7]])
    a1 = (transfer(0, -h) @ c)[:2]
    a2 = (transfer(1, h) @ c)[:2]
    q = np.linalg.solve(
        np.eye(2) + M * h * h / 2,
        j0(np.pi * h / 10) * ([1.5, 0.4] * a1 + [2, 0.3] * a2) / [3.5, 0.7],
    )
    print("one-step", h, q - c[:2])
with open("current.csv", "w") as f:
    w = csv.writer(f)
    w.writerow("delta group exact left right jump_RL se_jump jump_abs_plus_1.96se".split())
    for step in np.unique(d["delta"]):
        for g, (dl, dr) in enumerate([(1.5, 2), (0.4, 0.3)], 1):
            u = d[d["delta"] == step]
            idx = [np.where(u["x"] == x)[0][0] for x in [-1, -0.5, 0, 0.5, 1]]
            u = u[idx]
            l = dl * np.array([-1, 4, -3, 0, 0])
            r = dr * np.array([0, 0, 3, -4, 1])
            y = u["mean" + str(g)]
            err = np.linalg.norm((r - l) * u["se" + str(g)])
            w.writerow(
                [step, g, c[1 + g], l @ y, r @ y, (r - l) @ y, err, abs((r - l) @ y) + 1.96 * err]
            )
