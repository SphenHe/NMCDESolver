import numpy as np
from pathlib import Path

for file in Path("../IAEA-PWR-3D").glob("2.5_*.bin"):
    h = 2.5
    shape = (152, 68, 68)
    n = np.prod(shape)
    with open(file, "rb") as f:
        k = np.fromfile(f, "d", 1)[0]
        u, v = np.fromfile(f, "d", 2 * n).reshape((2, *shape))
        m = np.fromfile(f, "i").reshape(shape)
    for g, phi in enumerate((u, v)):
        D = np.array(([0, 1.5, 1.5, 1.5, 2, 2], [0, 0.4, 0.4, 0.4, 0.3, 0.3])[g])[m]
        S = np.where(m < 4, 0.02, 0.04) * u if g else np.where(m < 4, 0.135, 0) * v / k
        R = (
            np.array(([0, 0.03, 0.03, 0.03, 0.04, 0.04], [0, 0.08, 0.085, 0.13, 0.01, 0.055])[g])[m]
            * phi
        )
        for j in range(3):
            for side in [-1, 1]:
                dn = np.roll(D, -side, j)
                w = np.roll(phi, -side, j)
                ix = [slice(None)] * 3
                ix[j] = 0 if side < 0 else -1
                dn[tuple(ix)] = 0
                F = np.where(
                    dn > 0,
                    2 * D * dn / np.maximum(D + dn, 1e-10) / h**2 * (phi - w),
                    0.4692 * D / (D + 0.4692 * h / 2) * phi / h,
                )
                if j and side < 0:
                    F[tuple(ix)] = 0
                R += F
        print(
            file.name,
            g + 1,
            "max_res/max_source",
            np.max(abs(R - S)) / S.max(),
            "net_balance",
            abs((R - S).sum()) / S.sum(),
        )
