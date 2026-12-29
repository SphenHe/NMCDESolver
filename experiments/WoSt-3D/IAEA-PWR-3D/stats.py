import numpy as np

d = np.loadtxt("bench.csv", delimiter=",", skiprows=1)
print("quad change max", abs(d[:, 8:10] - d[:, 10:12]).max())
for p in (0, 1):
    a = d[d[:, 4] == p]
    print(
        "median ms",
        np.median(a[:, 5]),
        "quad RMSE",
        np.mean((a[:, 12:] - a[:, 10:12]) ** 2) ** 0.5,
        "FV RMSE",
        np.mean((a[:, 12:] - a[:, 6:8]) ** 2) ** 0.5,
    )
    print("mean first", a[:32].mean(0))
for g in [0, 1]:
    a = d[d[:, 4] == 1]
    b = d[d[:, 4] == 0]
    print(
        np.max(abs(a[:, 10 + g] / a[:, 6 + g] - 1)),
        np.median(
            np.var(b[:, 12 + g].reshape(-1, 32), axis=1)
            / np.var(a[:, 12 + g].reshape(-1, 32), axis=1)
        ),
    )
print("paired max rel", abs(a[:, 12:] / a[:, 6:8] - 1).max())
