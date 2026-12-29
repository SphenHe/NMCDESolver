from stats import *
import matplotlib.pyplot as plt

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#bac4cd",
        "axes.labelcolor": "#35475a",
        "text.color": "#182b43",
        "xtick.color": "#36495b",
        "ytick.color": "#36495b",
    }
)
z = np.arange(2.5, 380, 5)
seeds = range(271, 322, 10)
data = {}
names = ["Reverse WoSt", "ESS resampling", "Conditional pairing"]
colors = ["#3967cc", "#d25717", "#008471"]
with open("Q9-Curves.csv", "w", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(
        ["tip_cm", "method", "seed_or_statistic", "z_cm", "fast_flux", "thermal_flux", "p3_power"]
    )
    for t in [280, 300]:
        b = np.loadtxt("Profiles.csv", skiprows=1, delimiter=",")
        b = b[b[:, 0] == t]
        assert np.array_equal(b[:, 1], z)
        for zz, v in zip(z, b[:, 2:5]):
            w.writerow([t, "FVM 2.5 cm", "reference", zz, *v])
        a = np.array([[get([f"{i}_{t}_{s}"], 40)[0] for s in seeds] for i in range(3)])
        assert np.isfinite(a).all()
        data[t] = a, b[:, 2:5]
        for i in range(3):
            for s, x in zip([*seeds, "mean"], [*a[i], a[i].mean(0)]):
                for zz, v in zip(z, x):
                    w.writerow([t, names[i], s, zz, *v])
        print(t, a[:, :, 56:60, 2].mean((1, 2)), b[56:60, 4].mean())
for raw in (0, 1):
    fig, axs = plt.subplots(2, 3, figsize=(15, 8), sharex=True, sharey=True if raw else "col")
    fig.subplots_adjust(left=0.065, right=0.985, top=0.80, bottom=0.115, wspace=0.17, hspace=0.18)
    fig.suptitle(
        "Relative p3 power: six independent runs"
        if raw
        else "IAEA-PWR-3D: axial flux and relative power at two rod positions",
        fontsize=20,
        y=0.98,
    )
    for row, (t, (a, b)) in enumerate(data.items()):
        for j, ax in enumerate(axs[row]):
            ax.axvspan(280, 300, color="#e8ebf0", zorder=0)
            ax.grid(axis="y", alpha=0.23)
            ax.set_axisbelow(True)
            ax.set_xlim(0, 380)
            ax.set_xticks(range(0, 380, 50))
            ax.set_ylim(bottom=0)
            if raw:
                for y in a[j]:
                    ax.plot(z, y[:, 2], c=colors[j], alpha=0.42, lw=1)
                ax.plot(z, a[j, :, :, 2].mean(0), c=colors[j], lw=2.1)
            else:
                for i in range(3):
                    ax.plot(
                        z,
                        a[i, :, :, j].mean(0),
                        c=colors[i],
                        label=names[i],
                        lw=1.55,
                        marker=["s", "^", "o"][i],
                        ms=3.5,
                        markevery=(i, 4),
                    )
            ax.plot(z, b[:, 2 if raw else j], c="#202b3c", lw=1.65, ls="--", label="FVM (2.5 cm)")
            if not row:
                ax.set_title(
                    names[j]
                    if raw
                    else ["Fast flux at (40, 40)", "Thermal flux at (40, 40)", "Relative p3 power"][
                        j
                    ],
                    fontsize=14,
                    pad=9,
                )
            if not j:
                ax.set_ylabel(f"Tip: {t} cm", fontsize=13)
            if row:
                ax.set_xlabel("Axial position z (cm)")
            ax.autoscale(enable=True, axis="y")
            ax.set_ylim(bottom=0, top=None, auto=True)
    for ax in axs.flat:
        ax.set_ylim(bottom=0)
    if raw:
        fig.text(
            0.5,
            0.894,
            "Thin: individual runs   ·   Thick: six-run mean   ·   Dashed: FVM reference",
            ha="center",
            fontsize=12,
        )
    else:
        fig.legend(
            *axs[0, 0].get_legend_handles_labels(),
            loc="upper center",
            bbox_to_anchor=(0.5, 0.926),
            ncol=4,
            frameon=False,
        )
    fig.text(
        0.5,
        0.017,
        "40 generations   ·   6,144 histories per group   ·   Six shared seeds   ·   Shading: 280–300 cm   ·   No smoothing",
        ha="center",
        color="#54657a",
    )
    fig.savefig("" + ("Q9-Runs" if raw else "Q9-Curves") + ".png", dpi=180)
