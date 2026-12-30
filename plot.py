"""Plot the initial period changes and two designs for one fixed size."""

from pathlib import Path
import numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator

navy = "#163651"
green = "#007868"
orange = "#ba4e17"
pale = "#d7e4e2"
bg = "#f8faf8"
mpl.rcParams.update(
    {
        "font.size": 11,
        "font.family": "DejaVu Sans",
        "axes.labelcolor": navy,
        "xtick.color": navy,
        "ytick.color": navy,
        "text.color": navy,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "axes.facecolor": bg,
        "figure.facecolor": bg,
    }
)
fig = plt.figure(figsize=(11.8, 4.0))
ax = fig.add_axes([0.065, 0.19, 0.54, 0.65])
roots = [float(line.split()[3]) for line in Path("roots.txt").read_text().splitlines()]
changes = [-0.5 * np.log(2)] + roots[:5]
points = [-0.85] + changes + [3.9]
periods = [1, 4, 3, 4, 5, 6, 7]
ax.set_axisbelow(True)
ax.grid(axis="y", color=pale)
for i, z in enumerate(periods):
    l, r = points[i : i + 2]
    color = orange if i in [1, 2] else green
    ax.plot([l, r], [z, z], lw=3.4, c=color, solid_capstyle="butt")
    for x, j in [(l, i - 1), (r, i + 1)]:
        if 0 <= j < len(periods):
            ax.plot(
                x,
                z,
                marker="o",
                color=color,
                mfc=color if z < periods[j] else bg,
                ms=6,
                mew=1.6,
            )
ax.set_title("Least optimal period", loc="left", pad=11, weight="bold", fontsize=15)
ax.set_yticks(np.arange(1, 8))
ax.set_xlim(points[0], points[-1])
ax.set_ylim(0.65, 7.45)
ax.set_xlabel(r"$\log k$     (larger values allow slower relaxation)")
ax.tick_params(length=0, pad=7)
f = lambda z, k: np.arcsinh(k * np.sin(z))
for i, k in enumerate([1, 2]):
    a = np.arcsin(np.hypot(1, k) / (np.sqrt(3) * k))
    unit = (
        [2 * f(a, k), np.arcsinh(k) - f(2 * a - np.pi / 2, k), 2 * f(a, k), 0]
        if k == 1
        else [2 * f(np.pi / 4, k)] * 2 + [0]
    )
    v = np.tile(unit, 12 // len(unit))
    q = fig.add_axes([0.68, 0.58 - 0.385 * i, 0.30, 0.215])
    q.set_title(
        "12 bonds   /   k = %d   /   period %d" % (k, len(unit)),
        loc="left",
        pad=6,
        weight="bold",
        fontsize=12,
    )
    t = np.arange(12)
    q.bar(t, v, width=0.7, color=navy)
    q.scatter(t[v == 0], np.zeros(sum(v == 0)), s=29, c=orange, zorder=3)
    q.set_ylim(-0.25, 2.6)
    q.set_yticks([0, 2])
    q.set_ylabel(r"$2J_i$", rotation=0, labelpad=9)
    q.tick_params(length=0)
    q.set_xticks([])
    q.axhline(0, color=pale, zorder=-1)
fig.text(0.68, 0.092, "Orange dots mark zero couplings.", fontsize=11, color=orange)
fig.savefig("periods.png", dpi=210, bbox_inches="tight", pad_inches=0.22)
