"""Draw the report figures from results/. Run after run_study.py."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from run_study import curvature_limit

ROOT = Path(__file__).parent
OUT = ROOT / "figures"
S = json.loads((ROOT / "results/summary.json").read_text())
BLUE, RED, GREY = "#1f5fa8", "#c0392b", "#777777"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})


def save(fig, name):
    fig.tight_layout()
    fig.savefig(OUT / name, dpi=180)
    plt.close(fig)


def curvature():
    fig, ax = plt.subplots(figsize=(6, 3.8))
    radius = np.linspace(8, 90, 200)
    for mu, colour in ((0.3, RED), (0.6, BLUE), (1.0, GREY)):
        reach_per_mm = 1 / curvature_limit(mu, 1.0)[0]
        ax.plot(radius, reach_per_mm * radius, color=colour, label=f"support friction {mu}")
    ax.axhline(15, color="k", ls="--", lw=1)
    ax.text(89, 17, "15 mm reach", ha="right")
    ax.axvline(80, color="k", ls=":", lw=1)
    ax.text(79, 3, "80 mm sphere", ha="right")
    ax.set(
        xlabel="Radius of smooth surface (mm)", ylabel="Smallest workable P-to-support reach (mm)"
    )
    ax.legend(frameon=False)
    save(fig, "curvature_limit.png")


def capacity():
    rows = S["all_orientations"]
    d = [r["offset_mm"] for r in rows]
    fig, ax = plt.subplots(figsize=(6, 3.8))
    ax.fill_between(
        d,
        [r["worst_mass_g"] for r in rows],
        [r["best_mass_g"] for r in rows],
        color=BLUE,
        alpha=0.3,
        label="range over 44 pairs",
    )
    ax.axhline(20, color=RED, ls="--", label="20 g device")
    ax.set(xlabel="Centre-of-mass offset from P (mm)", ylabel="Mass held in every orientation (g)")
    ax.legend(frameon=False)
    save(fig, "mass_capacity.png")


def tolerance():
    rows = S["target_force"]
    x = [f"{r['target_N']:g} N" for r in rows]
    fig, ax = plt.subplots(figsize=(6, 3.8))
    bars = ax.bar(x, [r["slide_tolerance_mm"] for r in rows], color=BLUE, width=0.55)
    ax.bar_label(bars, fmt="%.2f")
    ax.axhline(1, color=RED, ls="--", label="1 mm placement error")
    ax.set(xlabel="Normal force at P", ylabel="Sideways error tolerated (mm)")
    ax.legend(frameon=False)
    save(fig, "placement_tolerance.png")


def undercut_sketch():
    c, s = np.cos(np.pi / 6), 0.5
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    for sign in (1, -1):
        tangent = np.array([s, sign * c])
        at = np.array([4, sign * 6])
        ax.plot(*np.array([at - 2.5 * tangent, at + 2.5 * tangent]).T, color=GREY, lw=4)
        ax.annotate(
            "",
            at + 3 * np.array([-c, sign * s]),
            at,
            arrowprops={"arrowstyle": "->", "color": BLUE, "lw": 2},
        )
        ax.text(5, sign * 6 - 0.2, "A" if sign > 0 else "B")
    ax.plot([0, 0], [-1.8, 1.8], color=GREY, lw=4)
    ax.annotate("", (3, 0), (0, 0), arrowprops={"arrowstyle": "->", "color": RED, "lw": 2})
    ax.text(-1.1, -0.2, "P")
    ax.text(6.6, 0, "outward →", va="center", color=GREY)
    ax.set(
        xlim=(-3, 10),
        ylim=(-9.5, 9.5),
        aspect="equal",
        xlabel="mm",
        ylabel="mm",
        title="Forces from the surface on the device",
    )
    save(fig, "undercut.png")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    for draw in (curvature, capacity, tolerance, undercut_sketch):
        draw()
