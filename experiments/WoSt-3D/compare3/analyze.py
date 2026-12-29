import numpy as np
import csv
import sys


# Separation of variables for 1 - phi/scale, summing opposite face pairs.
def exact(p, h=0, n=128):
    if h:
        n = int(10 / h)
    j = np.arange(1, 2 * n, 2)[:, None]
    f = j * np.pi / 20
    if h:
        b = 1 / n / np.tan(f * h / 2)
        l = (2 * np.sin(f * h / 2) / h) ** 2
    else:
        b = 4 / (j * np.pi)
        l = f * f
    r = np.sqrt(0.085 / 0.4 + l + l.T)
    if h:
        r = 2 * np.arcsinh(r * h / 2) / h
    z = 0
    for i in range(3):
        x, y, w = np.roll(p, i)
        z += np.sum(
            (b * np.sin(f * (10 + y)))
            @ (b * np.sin(f * (10 + w))).T
            * (np.exp(-r * (10 - x)) + np.exp(-r * (10 + x)))
            / (1 + np.exp(-20 * r))
        )
    return (1 - z) * 0.02 / 0.085


points = [[0, 0, 0], [2.5, 2.5, -5], [7.5, 5, 2.5]]


def reference_values():
    """Check the truncation error before comparing either sampling budget."""
    values = np.array([exact(p) for p in points])
    check = max(abs(values - [exact(p, n=64) for p in points]))
    if check >= 1e-10:
        raise ValueError(f"Series truncation check failed: {check}")
    return values


if __name__ == "__main__":
    ref = reference_values()

    print("exact", ref, "check", max(abs(ref - [exact(p, n=64) for p in points])))
    data = np.genfromtxt(sys.argv[1] if len(sys.argv) > 1 else "raw.csv", delimiter=",", names=True)
    with open("summary.csv", "w") as out:
        w = csv.writer(out)
        w.writerow("N method param median_batch_ms_per_point steps RMSE bias_rms".split())
        for N in np.unique(data["N"]):
            for a, h in [
                (0, 2.5),
                (0, 1.25),
                (0, 0.625),
                (0, 0.3125),
                (0, 0.15625),
                (1, 1e-5),
                (2, 1e-5),
                (3, 1e-5),
            ]:
                d = data[(data["method"] == a) & (data["param"] == h) & (data["N"] == N)]
                if not len(d):
                    continue
                e = d["estimate"] - ref[d["point"].astype(int)]
                ex = np.array([exact(p, h) for p in points]) if not a else ref
                row = [
                    int(N),
                    a,
                    h,
                    np.median(d["ms"].reshape(-1, 3).mean(1)),
                    d["steps"].mean(),
                    np.mean(e**2) ** 0.5,
                    np.mean((ex - ref) ** 2) ** 0.5 if not a else "",
                ]
                print(*[f"{x:.6g}" if x != "" else "-" for x in row])
                w.writerow(row)
                if N == 8192:
                    print(
                        "mean",
                        [
                            round(float(np.mean(d["estimate"][d["point"] == i])), 7)
                            for i in range(3)
                        ],
                        "target",
                        ex,
                    )
