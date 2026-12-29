import numpy as np
import matplotlib.pyplot as plt
import csv
from scipy.ndimage import map_coordinates


def load(h, t, ref=False):
    n = round(170 / h)
    m = round(380 / h) // (2 if ref else 1)
    with open(("ref" if ref else "") + f"{h}_{t}.bin", "rb") as f:
        k = np.fromfile(f, "d", 1)[0]
        a = np.fromfile(f, "d", 2 * m * n * n).reshape(2, m, n, n)
        mat = np.fromfile(f, "i").reshape(m, n, n)
    return k, a, mat


def sample(a, h, p):
    return np.stack([map_coordinates(g, (p[:, ::-1] / h - 0.5).T, order=1) for g in a], 1)


from time import perf_counter

rng = np.random.default_rng(297)


def quad(n):
    z, w = np.polynomial.legendre.leggauss(n)
    a = np.arange(2 * n) * np.pi / n
    v = np.sqrt(1 - z[:, None] ** 2)
    return np.stack(
        [v * np.cos(a), v * np.sin(a), np.broadcast_to(z[:, None], (n, 2 * n))], 2
    ).reshape(-1, 3), np.repeat(w / (4 * n), 2 * n)


rules = [quad(n) for n in (128, 256)]
with open("bench.csv", "w") as f:
    w = csv.writer(f)
    w.writerow("tip z R rep paired ms fv1 fv2 low1 low2 quad1 quad2 mc1 mc2".split())
    for t in (280, 300):
        k, a, m = load(2.5, t)
        for Z in (100, 190, 265, 290, 315):
            c = np.array([40, 40, Z])
            v = sample(a, 2.5, c[None])[0]
            A = np.array(
                [[0.03 / 1.5, -0.135 / k / 1.5], [-0.02 / 0.4, (0.13 if Z > t else 0.085) / 0.4]]
            )
            lam, U = np.linalg.eig(A)
            for R in (5, 8):
                assert R < min(10, abs(Z - t), Z - 20, 360 - Z)
                x = R * np.sqrt(abs(lam))
                T = (U * (x / np.where(lam > 0, np.sinh(x), np.sin(x)))) @ np.linalg.inv(U)
                q = [T @ (weight @ sample(a, 2.5, c + R * d)) for d, weight in rules]
                for i in range(-2, 32):
                    for p in (i % 2, 1 - i % 2):
                        start = perf_counter()
                        d = rng.normal(size=(32768 // (1 + p), 3))
                        d *= R / np.linalg.norm(d, axis=1)[:, None]
                        if p:
                            d = np.vstack([d, -d])
                        y = T @ sample(a, 2.5, c + d).mean(0)
                        dt = (perf_counter() - start) * 1000
                        if i >= 0:
                            w.writerow([t, Z, R, i, p, dt, *v, *q[0], *q[1], *y])
