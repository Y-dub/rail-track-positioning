"""Figures for the README (static PNGs)."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from . import simulate as sim  # noqa: E402

# Validated categorical palette (fixed order) + recessive inks
COLORS = {"raw_gps": "#257de0", "snap": "#f47230", "hmm": "#00b894", "hmm_kalman": "#f2a600"}
LABELS = {"raw_gps": "Raw GPS", "snap": "Nearest-track snap", "hmm": "HMM map matching",
          "hmm_kalman": "HMM + Kalman smoother"}
TEXT, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def network_figure(net, routes, path):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), gridspec_kw={"width_ratios": [1.5, 1]})
    ax = axes[0]
    for e in net.edges:
        ax.plot(e.coords[:, 0] / 1000, e.coords[:, 1], color=MUTED, lw=1.5)
    ax.annotate("branch runs 12 m from\nthe main line for 1.2 km", (2.9, 110), (1.0, 500),
                fontsize=9, color=TEXT, arrowprops={"arrowstyle": "-", "color": MUTED})
    ax.annotate("loop runs 6 m from\nthe main line for 2 km", (6.0, 150), (4.6, -320),
                fontsize=9, color=TEXT, arrowprops={"arrowstyle": "-", "color": MUTED})
    ax.axvspan(8.5, 9.3, color=GRID, zorder=0)
    ax.text(8.9, 900, "GPS outage\n(tunnel)", ha="center", fontsize=9, color=MUTED)
    ax.set_ylim(-400, 1150)
    ax.set_xlabel("km east", color=MUTED)
    ax.set_ylabel("metres north", color=MUTED)
    ax.set_title("Synthetic network", loc="left", color=TEXT, fontsize=11)
    _style(ax)

    # zoom: one run on the loop, 6 m from the main line
    route, outages = routes["loop"]
    run = sim.simulate(route, sim.SimConfig(outages=outages, seed=3))
    ax = axes[1]
    x0, x1 = 5600, 6200
    for e in net.edges:
        m = (e.coords[:, 0] > x0 - 50) & (e.coords[:, 0] < x1 + 50)
        if m.any():
            ax.plot(e.coords[m, 0], e.coords[m, 1], color=MUTED, lw=1.5)
    g = run.gps
    m = (g[:, 0] > x0) & (g[:, 0] < x1)
    ax.scatter(g[m, 0], g[m, 1], s=14, color=COLORS["raw_gps"], label="GPS fixes", zorder=3)
    tm = (run.xy_true[:, 0] > x0) & (run.xy_true[:, 0] < x1)
    ax.plot(run.xy_true[tm, 0], run.xy_true[tm, 1], color=TEXT, lw=2, label="true path (loop line)")
    ax.set_xlim(x0, x1)
    ys = run.xy_true[tm, 1]
    ax.set_ylim(ys.min() - 22, ys.max() + 22)
    main = net.edges[2].coords
    k = np.argmin(np.abs(main[:, 0] - (x1 - 40)))
    ax.text(main[k, 0], main[k, 1] - 3.5, "main line", ha="right", va="top", fontsize=9, color=MUTED)
    ax.set_ylabel("metres north (stretched)", color=MUTED)
    ax.set_xlabel("metres east", color=MUTED)
    ax.set_title("Zoom: train on the loop, 6 m from the main line", loc="left", color=TEXT, fontsize=11)
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    _style(ax)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def results_figure(summary, wrong_by_route, path):
    methods = list(COLORS)
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))

    ax = axes[0]
    zones = ["open", "parallel", "outage"]
    w = 0.2
    for i, mth in enumerate(methods):
        vals = [summary[(summary.method == mth) & (summary.zone == z)]["p95_m"].iloc[0] for z in zones]
        xs = np.arange(len(zones)) + (i - 1.5) * w
        ax.bar(xs, vals, w - 0.02, color=COLORS[mth], label=LABELS[mth])
        for x, v in zip(xs, vals, strict=False):
            ax.text(x, v + 0.4, f"{v:.0f}", ha="center", fontsize=8, color=TEXT)
    ax.set_xticks(range(len(zones)), ["Open track", "Parallel tracks", "GPS outage"])
    ax.set_ylabel("95th percentile error (m)", color=MUTED)
    ax.set_title("Defect location error (lower is better)", loc="left", color=TEXT, fontsize=11)
    ax.legend(frameon=False, fontsize=9)
    _style(ax)

    ax = axes[1]
    routes = list(wrong_by_route.index)
    names = {"main_line": "On main line\n(beside branch/loop)", "branch": "On branch\n(12 m from main)",
             "loop": "On loop\n(6 m from main)"}
    for i, mth in enumerate(methods):
        vals = [wrong_by_route.loc[r, mth] for r in routes]
        xs = np.arange(len(routes)) + (i - 1.5) * w
        ax.bar(xs, vals, w - 0.02, color=COLORS[mth])
        for x, v in zip(xs, vals, strict=False):
            ax.text(x, v + 0.8, f"{v:.0f}%", ha="center", fontsize=8, color=TEXT)
    ax.set_xticks(range(len(routes)), [names.get(r, r) for r in routes])
    ax.set_ylabel("defects placed on the wrong track (%)", color=MUTED)
    ax.set_title("Wrong-track rate where tracks run side by side", loc="left", color=TEXT, fontsize=11)
    _style(ax)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
