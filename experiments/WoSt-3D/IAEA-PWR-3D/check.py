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


def writer(name, header):
    w = csv.writer(open(name + ".csv", "w"))
    w.writerow(header.split())
    return w


w = writer("grid", "h dz tip keff Fp x y z pcm k_book Fp_book")
b = writer("balls", "tip z R group FV_center MC SE paired paired_SE variance_ratio")
fig, ax = plt.subplots(2, 3, figsize=(12, 7), layout="constrained")
for h, kr, fr in [(10, 1.02913, 2.5672), (5, 1.02864, 2.5035), (2.5, 1.02887, 2.4081)]:
    for t, ref in [(280, True), (280, False), (300, False)]:
        k, a, m = load(h, t, ref)
        dz = h * (1 + ref)
        p = 0.135 * a[1] * ((m > 0) & (m <= 3))
        idx = (np.array(np.unravel_index(p.argmax(), p.shape))[::-1] + 0.5) * [h, h, dz]
        if t == 280:
            k0 = k
        row = [
            h,
            dz,
            t,
            k,
            p.max(),
            *idx,
            1e5 * (1 / k0 - 1 / k),
            kr if ref else "",
            fr if ref else "",
        ]
        print(row)
        w.writerow(row)
        if ref:
            continue
        z = np.arange(h / 2, 380, h)
        uv = sample(a, h, np.column_stack((z * 0 + 40, z * 0 + 40, z)))
        norm = 0.135 * uv[:, 1] * ((z > 20) & (z < 360))
        np.savetxt(
            f"axis_{h}_{t}.csv",
            np.c_[z, uv, norm],
            delimiter=",",
            header="z,fast,thermal,power",
            comments="",
        )
        print(
            t,
            "mean 280-300",
            norm[(z > 280) & (z < 300)].mean(),
            "adj",
            norm[(z > 260) & (z < 280)].mean(),
        )
        if h != 2.5:
            continue
        mid = a[:, 75:77].mean(1)
        mid[:, m[75] == 0] = np.nan
        for j in range(2):
            np.savetxt(f"mid_{t}_{j + 1}.csv", mid[j], delimiter=",")
            ar = ax[int(t == 300), j]
            im = ar.imshow(
                mid[j], origin="lower", extent=(0, 170, 0, 170), vmin=0, vmax=[100, 30][j]
            )
            fig.colorbar(im, ax=ar, shrink=0.76)
            ar.set_title(f"G{j + 1}   z=190 cm   tip={t} cm")
            ax[j, 2].plot(z, [uv[:, 0], norm][j], label=f"{t} cm")
        # Diagonalize the coupled local elliptic operator, use surface data only
        for Z in (100, 190, 265, 290, 315):
            c = np.array([40, 40, Z])
            v = sample(a, h, c[None])[0]
            A = np.array(
                [[0.03 / 1.5, -0.135 / k / 1.5], [-0.02 / 0.4, (0.13 if Z > t else 0.085) / 0.4]]
            )
            lam, U = np.linalg.eig(A)
            for R in (5, 8):
                assert R < min(10, abs(Z - t), Z - 20, 360 - Z)
                x = R * np.sqrt(abs(lam))
                T = (U * (x / np.where(lam > 0, np.sinh(x), np.sin(x)))) @ np.linalg.inv(U)
                rng = np.random.default_rng(10000 * t + Z * 10 + R)

                def directions(n):
                    d = rng.normal(size=(n, 3))
                    return R * d / np.linalg.norm(d, axis=1)[:, None]

                d = directions(16384)
                y = sample(a, h, c + directions(32768)) @ T.T
                yp = sample(a, h, c + np.vstack((d, -d))) @ T.T
                for j in (0, 1):
                    a1 = y[:, j]
                    a2 = yp[:, j].reshape(2, -1).mean(0)
                    s1 = a1.std(ddof=1) / np.sqrt(a1.size)
                    s2 = a2.std(ddof=1) / np.sqrt(a2.size)
                    b.writerow([t, Z, R, j + 1, v[j], a1.mean(), s1, a2.mean(), s2, (s1 / s2) ** 2])
for j in range(2):
    ar = ax[j, 2]
    ar.set_title(["Fast flux at (40,40)", "Relative power at (40,40)"][j])
    ar.legend()
    ar.set_xlabel("z (cm)")
    ar.grid(alpha=0.2)
fig.savefig("Q9.png", dpi=155)
# Independent exact 3-D solutions. No mesh input. Repeated equal-budget trials.
from time import perf_counter

w2 = writer("exact", "mode N repeat method estimate truth seconds")
rng = np.random.default_rng(718)
for mode in ["positive", "negative"]:
    lam0 = 0.04 if mode == "positive" else -0.04
    R = 5.0
    x = R * np.sqrt(abs(lam0))
    weight = x / (np.sinh(x) if lam0 > 0 else np.sin(x))
    for N in [512, 2048, 8192]:
        for rep in range(128):
            for paired in [rep % 2, 1 - rep % 2]:
                start = perf_counter()
                d = directions(N // (1 + paired))
                if paired:
                    d = np.concatenate([d, -d])
                a0 = d @ np.array([1.0, 2.0, 3.0]) / np.sqrt(14) * np.sqrt(abs(lam0))
                y = np.exp(a0) if lam0 > 0 else np.cos(a0) + np.sin(a0)
                value = y.mean() * weight
                dt = perf_counter() - start
                w2.writerow([mode, N, rep, paired, value, 1, dt])
