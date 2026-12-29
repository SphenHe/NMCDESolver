"""Rebuild results from archived 40-generation records using Python 3 only."""

from pathlib import Path
import csv
import statistics as st
import math

root = Path(__file__).resolve().parent
v = root / "WoSt-IAEA-PWR-3D/variance"
out = root / "results"
out.mkdir(exist_ok=True)


def table(p):
    with p.open() as f:
        return list(csv.DictReader(f))


with (v / "Profiles.csv").open() as f:
    profiles = list(csv.reader(f))[1:]
diag = table(v / "diagnostics.csv")
rows = []
summary = []
for tip in (280, 300):
    ref = [float(r[4]) for r in profiles if float(r[0]) == tip]
    assert len(ref) == 76
    for mode in (0, 1, 2):
        values = []
        seeds = list(range(271, 322, 10)) + ([] if mode == 1 else list(range(1107, 1111)))
        for seed in seeds:
            p = v / f"{mode}_{tip}_{seed}.csv"
            with p.open() as f:
                a = {(int(i), int(g)): float(x) for i, g, x in csv.reader(f) if int(g) in (20, 40)}

            def z(g):
                return st.mean(a[i, g] for i in range(-6, 0))

            h = z(40)
            k = (h / z(20)) ** 0.05
            power = [a.get((i * 3 + 2, 40), 0) / h for i in range(76)]
            err = 100 * math.sqrt(
                sum((x - y) ** 2 for x, y in zip(power, ref)) / sum(y * y for y in ref)
            )
            log = p.with_suffix(".log").read_text().splitlines()
            assert len(log) == 762
            result = [
                k,
                st.mean(power[56:60]),
                err,
                float(log[-1].split()[0]),
                int(log[-2].split()[1]) / 1024,
            ]
            rows.append([tip, mode, seed, *result])
            values.append(result)
        ks, ps, es, ts, ms = zip(*values)
        rmse = math.sqrt(st.mean(x * x for x in es))
        d = next(
            r
            for r in diag
            if r["stage"] == ("first" if mode == 1 else "all")
            and r["channel"] == "power"
            and int(r["tip"]) == tip
            and int(r["mode"]) == mode
        )
        for col, x in [
            ("single_RMSE_percent", rmse),
            ("cpu_median_s", st.median(ts)),
            ("peak_MiB", max(ms)),
        ]:
            assert math.isclose(float(d[col]), x), (tip, mode, col, x)
        summary.append(
            [
                tip,
                mode,
                len(ks),
                st.mean(ks),
                st.stdev(ks),
                st.mean(ps),
                st.mean(ref[56:60]),
                rmse,
                d["mean_error_percent"],
                d["sd_percent"],
                st.median(ts),
                max(ms),
            ]
        )
for name, header, data in [
    ("runs", "tip_cm mode seed k_eff p3_280_300 power_error_pct cpu_s peak_MiB", rows),
    (
        "summary",
        "tip_cm mode n k_mean k_sd p3_280_300_mean p3_280_300_FVM power_single_RMSE_pct power_mean_error_pct power_sd_pct cpu_median_s peak_MiB",
        summary,
    ),
]:
    with (out / (name + ".csv")).open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header.split())
        w.writerows(data)
print(len(rows), "runs verified")
