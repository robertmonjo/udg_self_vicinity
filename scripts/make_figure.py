"""
Figure 1 of the paper: reduced chi-square of HMG against the vicinity-scale
factor s, and of the global LCDM fit against the halo-to-baryon mass ratio f.

Top row: the six gas-rich UDGs. Bottom row: the three of them whose observed
speed exceeds the Newtonian one. Reduced values use N - 1 degrees of freedom
for the one-parameter curves (HMG, best-fit LCDM) and N for the fixed inputs
(Newton, MOND, cosmological halo). The vertical axis is log10(1 + log10 chi2_nu),
which expands the region around unity.

Writes figures/fig_chi2_branches.pdf and .png.
"""

from __future__ import annotations

import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

import udg_models as M
from parameters import ROOT

FIGURES = ROOT / "figures"

COLOUR = {"hmg": "#7C3AED", "newton": "#2C7A3F", "mond": "#0E8F94", "cdm": "#C2570A", "guide": "#9aa0a6"}
S_AXIS = (1.0e-3, 1.0e3)
F_AXIS = (1.0e-2, 1.0e3)
Y_AXIS = (0.66, 520.0)
Y_TICKS = [0.7, 1, 1.5, 2, 3, 5, 10, 30, 100, 300]
CURVE_POINTS = 4000

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif"],
    "mathtext.fontset": "dejavuserif",
    "font.size": 10.5,
    "axes.linewidth": 0.8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.minor.visible": True,
})


def forward(y):
    return np.log10(1.0 + np.log10(np.clip(np.asarray(y, float), Y_AXIS[0] / 2.0, None)))


def inverse(t):
    return 10.0 ** (10.0 ** np.asarray(t, float) - 1.0)


def y_fraction(chi2_nu: float) -> float:
    lo, hi = forward(Y_AXIS[0]), forward(Y_AXIS[1])
    return float((forward(chi2_nu) - lo) / (hi - lo))


def x_fraction(x: float, axis: tuple[float, float]) -> float:
    return float((math.log10(x) - math.log10(axis[0])) / (math.log10(axis[1]) - math.log10(axis[0])))


def analyse(sample: list[M.Galaxy]) -> dict:
    n = len(sample)
    fit_dof, fixed_dof = n - 1, n
    s = np.logspace(math.log10(S_AXIS[0]), math.log10(S_AXIS[1]), CURVE_POINTS)
    f = np.logspace(math.log10(F_AXIS[0]), math.log10(F_AXIS[1]), CURVE_POINTS)
    reciprocal, outer = M.reciprocal_basin(sample), M.outer_basin(sample)
    f_best, chi2_cdm_best = M.cdm_best_fit(sample)
    f_cosmo = M.cosmological_ratio(sample)
    return dict(
        s=s, hmg_curve=np.array([M.chi2_hmg(sample, x) for x in s]) / fit_dof,
        f=f, cdm_curve=np.array([M.chi2_cdm(sample, x) for x in f]) / fit_dof,
        reciprocal=reciprocal, outer=outer,
        reciprocal_nu=reciprocal.chi2_min / fit_dof, outer_nu=outer.chi2_min / fit_dof,
        newton_nu=M.chi2(sample, M.v_newton) / fixed_dof, mond_nu=M.chi2(sample, M.v_mond) / fixed_dof,
        f_best=f_best, cdm_best_nu=chi2_cdm_best / fit_dof,
        f_cosmo=f_cosmo, cdm_cosmo=M.chi2_cdm(sample, f_cosmo), cdm_cosmo_nu=M.chi2_cdm(sample, f_cosmo) / fixed_dof,
    )


def label_box(ax, tag: str) -> None:
    ax.text(0.035, 0.955, tag, transform=ax.transAxes, fontsize=9.5, va="top", ha="left", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85))


def panel_hmg(ax, d: dict, tag: str) -> None:
    ax.set_xlim(*S_AXIS)
    ax.axvspan(S_AXIS[0] / 10.0, 1.0, color=COLOUR["hmg"], alpha=0.06, lw=0)
    if d["mond_nu"] <= Y_AXIS[1]:
        ax.axhline(d["mond_nu"], color=COLOUR["mond"], lw=1.1, ls=(0, (5, 2)))
        ax.text(1.5e-3, d["mond_nu"] * 1.13, "MOND", color=COLOUR["mond"], fontsize=8.2, va="bottom", ha="left")
    ax.axhline(d["cdm_best_nu"], color=COLOUR["cdm"], lw=1.1, ls=(0, (5, 2)))
    ax.text(2.0, d["cdm_best_nu"] * 1.07, r"$\Lambda$CDM (best)", color=COLOUR["cdm"], fontsize=8.0,
            va="bottom", ha="center")
    ax.axhline(d["newton_nu"], color=COLOUR["newton"], lw=1.2, ls=(0, (5, 2)))
    ax.text(6e2, d["newton_nu"] * 0.93, "Newton", color=COLOUR["newton"], fontsize=8.2, va="top", ha="right")

    backing = dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.7)
    ax.text(0.37, 0.965, "reciprocal\n" + r"basin ($s<1$)", transform=ax.transAxes, color=COLOUR["hmg"],
            fontsize=7.6, ha="center", va="top", linespacing=1.1, bbox=backing)
    ax.text(0.725, 0.965, "outer\n" + r"basin ($s\geq1$)", transform=ax.transAxes, color=COLOUR["guide"],
            fontsize=7.6, ha="center", va="top", linespacing=1.1, bbox=backing)

    ax.plot(d["s"], d["hmg_curve"], color=COLOUR["hmg"], lw=1.9, zorder=5)

    ya = y_fraction(d["outer_nu"])
    ax.annotate(rf"asymptotic $\chi^2_\nu\!\simeq\!{d['outer_nu']:.1f}$", xy=(0.93, ya), xycoords=ax.transAxes,
                xytext=(0.84, ya + 0.22), textcoords=ax.transAxes, fontsize=8.0, color=COLOUR["hmg"],
                ha="center", va="bottom", arrowprops=dict(arrowstyle="-", color=COLOUR["hmg"], lw=0.7))

    s_best = d["reciprocal"].s_best
    xm, ym = x_fraction(s_best, S_AXIS), y_fraction(d["reciprocal_nu"])
    ax.plot([s_best], [d["reciprocal_nu"]], "o", color=COLOUR["hmg"], ms=5, zorder=6)
    ax.annotate(rf"$\chi^2_\nu\!\simeq\!{d['reciprocal_nu']:.2f}$", xy=(xm, ym), xycoords=ax.transAxes,
                xytext=(max(xm - 0.03, 0.02), min(ym + 0.13, 0.9)), textcoords=ax.transAxes, fontsize=8.6,
                color=COLOUR["hmg"], ha="right", arrowprops=dict(arrowstyle="-", color=COLOUR["hmg"], lw=0.7))

    s_limit, inverse_limit = d["outer"].limit, d["reciprocal"].limit
    ax.axvline(s_limit, color=COLOUR["guide"], lw=0.9, ls=":")
    ax.axvline(1.0 / inverse_limit, color=COLOUR["guide"], lw=0.9, ls=":")
    ax.text(s_limit * 1.28, 0.70, rf"$s>{s_limit:.1f}$", color=COLOUR["guide"], fontsize=7.4, rotation=90,
            va="bottom", ha="left")
    ax.text(1.28 / inverse_limit, 0.70, rf"$1/s>{inverse_limit:.1f}$", color=COLOUR["guide"], fontsize=7.4,
            rotation=90, va="bottom", ha="left")
    label_box(ax, tag)


def panel_cdm(ax, d: dict, tag: str) -> None:
    ax.set_xlim(*F_AXIS)
    ax.axvspan(F_AXIS[0] / 10.0, 1.0, color=COLOUR["cdm"], alpha=0.07, lw=0)
    ax.text(0.205, 0.80, "sub-baryonic\n" + r"($M_h<M_{\rm bar}$)", transform=ax.transAxes, color=COLOUR["cdm"],
            fontsize=8.0, ha="center", va="top", linespacing=1.05)
    ax.axhline(d["reciprocal_nu"], color=COLOUR["hmg"], lw=1.1, ls=(0, (5, 2)))
    ax.text(7e2, d["reciprocal_nu"] * 1.07, "HMG (best)", color=COLOUR["hmg"], fontsize=8.0, va="bottom", ha="right")
    ax.axhline(d["newton_nu"], color=COLOUR["newton"], lw=1.2, ls=(0, (5, 2)))
    ax.text(7e2, d["newton_nu"] * 0.93, "Newton", color=COLOUR["newton"], fontsize=8.2, va="top", ha="right")

    ax.plot(d["f"], d["cdm_curve"], color=COLOUR["cdm"], lw=1.9, zorder=5)

    xm, ym = x_fraction(d["f_best"], F_AXIS), y_fraction(d["cdm_best_nu"])
    ax.plot([d["f_best"]], [d["cdm_best_nu"]], "o", color=COLOUR["cdm"], ms=5, zorder=6)
    ax.annotate(rf"best fit $f\!\simeq\!{d['f_best']:.2g}$" + "\n" + rf"$\chi^2_\nu\!\simeq\!{d['cdm_best_nu']:.2f}$",
                xy=(xm, ym), xycoords=ax.transAxes, xytext=(xm + 0.06, ym + 0.15), textcoords=ax.transAxes,
                fontsize=8.0, color=COLOUR["cdm"], ha="left", va="bottom",
                arrowprops=dict(arrowstyle="-", color=COLOUR["cdm"], lw=0.7))

    xc, yc = x_fraction(d["f_cosmo"], F_AXIS), y_fraction(d["cdm_cosmo_nu"])
    ax.plot([d["f_cosmo"]], [d["cdm_cosmo_nu"]], "s", color=COLOUR["cdm"], ms=5, zorder=6, mfc="white")
    ax.annotate("cosmological halo\n" + rf"$f\!\simeq\!{d['f_cosmo']:.0f},\ \chi^2\!\simeq\!{d['cdm_cosmo']:.0f}$",
                xy=(xc, yc), xycoords=ax.transAxes, xytext=(xc - 0.05, yc - 0.16), textcoords=ax.transAxes,
                fontsize=8.0, color=COLOUR["cdm"], ha="right", va="top",
                arrowprops=dict(arrowstyle="-", color=COLOUR["cdm"], lw=0.7))
    label_box(ax, tag)


def main() -> None:
    full = M.load_sample()
    rows = [analyse(full), analyse(M.above_newton(full))]

    fig, axes = plt.subplots(2, 2, figsize=(7.3, 6.7), sharey=True, sharex="col")
    fig.subplots_adjust(left=0.135, right=0.975, bottom=0.085, top=0.985, wspace=0.15, hspace=0.06)
    for ax in axes.flat:
        ax.set_xscale("log")
        ax.set_yscale("function", functions=(forward, inverse))
        ax.set_ylim(*Y_AXIS)
        ax.yaxis.set_major_locator(FixedLocator(Y_TICKS))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _pos: f"{v:g}"))

    for row, (d, (tag_hmg, tag_cdm)) in enumerate(zip(rows, (("(a)", "(b)"), ("(c)", "(d)")))):
        panel_hmg(axes[row, 0], d, f"{tag_hmg} HMG")
        panel_cdm(axes[row, 1], d, rf"{tag_cdm} $\Lambda$CDM")

    axes[1, 0].set_xlabel(r"vicinity-scale factor $s$")
    axes[1, 1].set_xlabel(r"halo-to-baryon mass ratio $f=M_h/M_{\rm bar}$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$\chi^2_\nu$")
    fig.text(0.028, 0.755, "six gas-rich UDGs", rotation=90, va="center", ha="center", fontsize=9.5,
             fontweight="bold", color="0.25")
    fig.text(0.028, 0.305, r"three UDGs with $v_{\rm obs}>v_{\rm N}$", rotation=90, va="center", ha="center",
             fontsize=9.5, fontweight="bold", color="0.25")

    FIGURES.mkdir(exist_ok=True)
    # no creation date in the files, so that the same inputs give the same bytes
    fig.savefig(FIGURES / "fig_chi2_branches.pdf", metadata={"CreationDate": None})
    fig.savefig(FIGURES / "fig_chi2_branches.png", dpi=220)
    print(f"written: {FIGURES / 'fig_chi2_branches.pdf'}")


if __name__ == "__main__":
    main()
