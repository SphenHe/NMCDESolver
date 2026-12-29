from stats import *
import matplotlib.pyplot as plt

z = np.arange(2.5, 380, 5)
fig, axs = plt.subplots(2, 3, figsize=(12, 6.7), sharex="col")
out = open("diagnostics.csv", "w")
w = csv.writer(out)
w.writerow(
    "stage tip mode n cpu_median_s peak_MiB resamples ESS40 roots40 channel sd_percent single_RMSE_percent mean_error_percent roughness_percent".split()
)
profiles = open("pointwise.csv", "w")
v = csv.writer(profiles)
v.writerow("tip mode z fast_mean thermal_mean power_mean fast_sd thermal_sd power_sd".split())
for row, t in enumerate([280, 300]):
    for stage in ["first", "check", "all"]:
        for m in [0, 1, 2] if stage == "first" else [0, 2]:
            a, f, g, c, mem, sd, e = run(m, t, stage)
            assert len(a) == dict(first=6, check=4, all=10)[stage]
            y = a.mean(0)
            errmean = err(y, f)
            rough = 100 * np.sqrt(
                np.mean(np.diff(a - f, axis=1) ** 2, axis=(0, 1)) / np.mean(f * f, axis=0)
            )
            for j, name in enumerate(["fast", "thermal", "power"]):
                w.writerow(
                    [
                        stage,
                        t,
                        m,
                        len(a),
                        np.median(c),
                        max(mem),
                        40 * g[:, :, :, 5].mean(),
                        *g[:, :, -1, 2:4].mean((0, 1)),
                        name,
                        sd[j],
                        e[j],
                        errmean[j],
                        rough[j],
                    ]
                )
            if stage != "all":
                continue
            sig = a.std(0, ddof=1)
            for zi, yi, si in zip(z, y, sig):
                v.writerow([t, m, zi, *yi, *si])
            color = ["#c44c25", None, "#007c7a"][m]
            label = ["Original", None, "Pair averaging"][m]
            for j in range(3):
                ax = axs[row, j]
                ax.plot(z, sig[:, j], color=color, lw=1.4, label=label)
                ax.grid(alpha=0.15)
                ax.set_ylim(bottom=0)
                if not row:
                    ax.set_title(["Fast flux", "Thermal flux", "p3 power"][j])
                if row:
                    ax.set_xlabel("z (cm)")
                if j == 0:
                    ax.set_ylabel(f"Tip {t} cm   /   SD")
                if m == 2:
                    ax.text(
                        0.03,
                        0.93,
                        f"Paired relative SD  {sd[j]:.2f}%",
                        transform=ax.transAxes,
                        va="top",
                        color=color,
                        fontsize=9,
                    )
fig.suptitle(
    "Pointwise sample standard deviation   |   10 seeds, 40 cycles, no smoothing", fontsize=14
)
fig.legend(
    *axs[0, 0].get_legend_handles_labels(),
    loc="upper center",
    ncol=2,
    bbox_to_anchor=(0.5, 0.947),
    frameon=False,
)
fig.tight_layout(rect=[0, 0, 1, 0.905])
fig.savefig("Variance.png", dpi=170)
