"""Half-flux patch locations and independent finite-growth diagnostics."""

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from pathlib import Path

green = "#056457"
navy = "#162f4c"
amber = "#b4510c"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": navy,
        "xtick.color": navy,
        "ytick.color": navy,
        "axes.labelcolor": navy,
    }
)
fig, (a, b) = plt.subplots(
    1, 2, figsize=(9.5, 2.55), gridspec_kw=dict(width_ratios=[1, 1.45])
)
eps = 1 / 64
dx = 0.75 * eps**1.5
dy = 10 / 3 * eps**0.5
x0 = np.sqrt(0.75) * eps / (5 / 3)
for sign, hue, name in [(1, green, "P"), (-1, amber, "N")]:
    a.add_patch(
        Rectangle((sign * x0 - dx, -dy), 2 * dx, 2 * dy, ec=hue, fc=hue, alpha=0.82)
    )
    a.text(sign * x0, 0, name, color="white", va="center", ha="center", weight="bold")
a.set(
    xlim=(-0.014, 0.014),
    ylim=(-0.5, 0.5),
    xticks=[-0.01, 0, 0.01],
    yticks=[-0.4, 0, 0.4],
    xlabel=r"$v_1$   (streaming axis)",
    ylabel=r"$v_2$",
)
a.set_title(r"Core projections at $M=4^6$", fontsize=11, weight="bold")
data = Path("direct_output.txt").read_text().splitlines()
t = np.array([int(z.split()[0].split("^")[1]) for z in data])
v = np.array([float(z.split()[-1]) for z in data])
L = 1825 * np.sqrt(3) / 1296 - 169 / 135
b.axhline(L, ls="--", color=amber)
b.text(20, 1.189, "trial limit   1.18719", color=amber, ha="right")
b.plot(t, v, color=green, lw=1.6, marker="o", ms=5)
b.set(
    xticks=t,
    ylim=(1.184, 1.211),
    xlabel=r"$n$    for $M=4^n$",
    ylabel=r"$\sqrt{M}\,(\sqrt{3}/2-\gamma)$",
)
b.set_title("Growth loss for the trial family", fontsize=11, weight="bold")
for ax in (a, b):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#bdced5")
    ax.tick_params(length=3, color="#bdced5")
fig.tight_layout()
fig.savefig("patches.png", dpi=220, bbox_inches="tight")
