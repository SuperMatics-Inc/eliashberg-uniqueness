from __future__ import annotations

import json
from decimal import Decimal, ROUND_DOWN
from math import cos, pi, radians, sin
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.titlesize": 10,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def save(fig: plt.Figure, name: str) -> None:
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{name}.png", dpi=190, bbox_inches="tight")
    plt.close(fig)


def add_arrow(ax: plt.Axes, start: tuple[float, float], end: tuple[float, float], *, color: str, ls: str, lw: float = 1.8) -> None:
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=12, linewidth=lw, linestyle=ls, color=color))


def folding_schematic() -> None:
    fig, (before, profile) = plt.subplots(1, 2, figsize=(7.1, 2.7), gridspec_kw={"width_ratios": [1.08, 1]})
    color = "#235789"
    accent = "#c74b50"
    before.axhline(0, color="#697386", lw=0.8)
    before.axvline(0, color="#697386", lw=0.8)
    before.set_aspect("equal", adjustable="box")
    before.set_xlim(-0.15, 1.15)
    before.set_ylim(-0.9, 1.1)
    before.set_xticks([])
    before.set_yticks([])
    before.set_xlabel("transverse component")
    before.set_ylabel("longitudinal component")
    before.spines[["top", "right"]].set_visible(False)
    before.spines[["left", "bottom"]].set_color("#aab1bc")
    phi, psi = radians(30), radians(120)
    gamma = (phi + psi) / 2
    gamma_hat = min(gamma, pi - gamma)
    add_arrow(before, (0.0, 0.0), (sin(phi), cos(phi)), color=accent, ls="--", lw=1.5)
    add_arrow(before, (0.0, 0.0), (sin(psi), -cos(psi)), color=accent, ls="--", lw=1.5)
    for sign in (1, -1):
        add_arrow(before, (0.0, 0.0), (sin(gamma_hat), sign * cos(gamma_hat)), color=color, ls="-", lw=2.0)
    before.text(0.64, 0.85, r"$\phi,\;\psi$", color=accent, ha="left")
    before.text(0.65, -0.47, r"$\widehat\gamma,\;\delta=0$", color=color, ha="center")
    before.set_title("(a) Align and fold a mirror pair", loc="left", pad=7)
    before.text(0.50, -0.74, "Dashed: before\nSolid: folded", ha="center", va="center", fontsize=7.5, color="#46505f")

    rho = [i / 200 for i in range(201)]
    g = [1 - (1 - r) ** 0.5 for r in rho]
    profile.plot(rho, g, color=color, lw=2.2, label=r"$g(\rho)=1-\sqrt{1-\rho}$")
    profile.plot([0, 1], [0, 1], color=accent, lw=1.4, ls="--", label="endpoint chord")
    profile.fill_between(rho, g, rho, color="#dcebf4", alpha=0.8)
    profile.set_xlim(0, 1)
    profile.set_ylim(0, 1)
    profile.set_xlabel(r"squared transverse density $\rho$")
    profile.set_ylabel(r"$g(\rho)$")
    profile.set_title("(b) Strictly convex density profile", loc="left", pad=7)
    profile.grid(color="#d9dee7", lw=0.6, alpha=0.75)
    profile.legend(frameon=False, fontsize=7.5, loc="upper left")
    fig.tight_layout(w_pad=2.1)
    save(fig, "folding-schematic")


def branch_gap() -> None:
    data = json.loads((ROOT / "certificates" / "branch-enclosures.json").read_text(encoding="utf-8"))
    if data.get("status") != "CERTIFIED" or not data.get("calculated_not_measured"):
        raise ValueError("branch enclosure source is not the certified calculated artifact")
    labels = [("frozen", "Frozen exterior"), ("hard", "Hard cutoff")]
    lower_micro = [Decimal(data["gaps"][key][0]) * Decimal(1_000_000) for key, _ in labels]
    fig, ax = plt.subplots(figsize=(6.7, 2.45))
    colors = ["#3f7f93", "#d18138"]
    for y, (value, color) in enumerate(zip(lower_micro, colors)):
        shown = value.quantize(Decimal("0.00001"), rounding=ROUND_DOWN)
        ax.barh(y, float(shown), height=0.40, color=color, edgecolor="none")
        ax.text(float(shown) + 0.055, y, rf"$\geq {shown:.5f}$", va="center", ha="left", fontsize=8.5, color="#202a35")
    ax.set_yticks([0, 1], [label for _, label in labels])
    ax.invert_yaxis()
    ax.set_xlim(0, 4.25)
    ax.set_xlabel(r"certified lower bound on $\Delta\mathcal{H}$ ($10^{-6}$ energy units)")
    ax.set_title("The common-phase branch has lower certified energy", loc="left", pad=10)
    ax.grid(axis="x", color="#d9dee7", lw=0.7)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#aab1bc")
    ax.tick_params(axis="y", length=0, pad=8)
    ax.text(0, -0.78, "Calculated interval bounds, not measurements.", fontsize=7.5, color="#46505f")
    fig.tight_layout()
    save(fig, "certified-branch-gap")


if __name__ == "__main__":
    folding_schematic()
    branch_gap()
