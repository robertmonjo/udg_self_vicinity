"""
Fit and compare the four models on the six gas-rich UDGs and on the three of
them whose observed speed exceeds the Newtonian one.

Writes to outputs/ (or to the directory given with --out):

  model_comparison.csv   Table 1 of the paper and the values quoted for the
                         three-galaxy subsample: chi2, degrees of freedom,
                         reduced chi2 and fitted parameter of every model
  hmg_basins.csv         both HMG basins: best s, minimum chi2 and the
                         one-sided 95 per cent limit
  velocities.csv         per-galaxy speeds at r_sys for every model
  cosmological_halo.csv  per-galaxy halo mass from abundance matching
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import udg_models as M
from parameters import ROOT

SAMPLES = {
    "six_udgs": lambda sample: sample,
    "above_newton": M.above_newton,
}


def write_csv(path: Path, header: list[str], rows: list[list]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def fmt(x: float) -> str:
    return "inf" if math.isinf(x) else f"{x:.6g}"


def fit_sample(sample: list[M.Galaxy]) -> dict:
    n = len(sample)
    reciprocal = M.reciprocal_basin(sample)
    outer = M.outer_basin(sample)
    f_best, chi2_cdm_best = M.cdm_best_fit(sample)
    f_cosmo = M.cosmological_ratio(sample)
    # (model, fitted parameters k, chi2, parameter name, parameter value)
    models = [
        ("MOND", 0, M.chi2(sample, M.v_mond), "", math.nan),
        ("LCDM cosmological halo", 0, M.chi2_cdm(sample, f_cosmo), "f", f_cosmo),
        ("HMG outer basin", 1, outer.chi2_min, "s", outer.s_best),
        ("LCDM best fit", 1, chi2_cdm_best, "f", f_best),
        ("Newton", 0, M.chi2(sample, M.v_newton), "", math.nan),
        ("HMG reciprocal basin", 1, reciprocal.chi2_min, "s", reciprocal.s_best),
    ]
    return dict(n=n, reciprocal=reciprocal, outer=outer, f_best=f_best, f_cosmo=f_cosmo, models=models)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=ROOT / "outputs")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    full = M.load_sample()
    comparison, basins = [], []
    fits = {}
    for name, select in SAMPLES.items():
        sample = select(full)
        fit = fits[name] = fit_sample(sample)
        for model, k, chi2, pname, pvalue in fit["models"]:
            dof = fit["n"] - k
            comparison.append([name, model, fit["n"], k, f"{chi2:.6f}", dof, f"{chi2 / dof:.6f}",
                               pname, "" if math.isnan(pvalue) else fmt(pvalue)])
        for basin, b, side in (("reciprocal", fit["reciprocal"], "1/s"), ("outer", fit["outer"], "s")):
            basins.append([name, basin, fmt(b.s_best), f"{b.chi2_min:.6f}", side, f"{b.limit:.6f}"])
        print(f"{name} (N = {fit['n']})")
        for model, k, chi2, pname, pvalue in fit["models"]:
            extra = "" if math.isnan(pvalue) else f"   {pname} = {fmt(pvalue)}"
            print(f"  {model:24s} chi2 = {chi2:9.3f}   chi2_nu = {chi2 / (fit['n'] - k):8.3f}{extra}")
        print(f"  one-sided 95 per cent limits: s > {fit['outer'].limit:.1f}, 1/s > {fit['reciprocal'].limit:.1f}")

    write_csv(args.out / "model_comparison.csv",
              ["sample", "model", "n_galaxies", "k", "chi2", "dof", "chi2_nu", "parameter", "value"], comparison)
    write_csv(args.out / "hmg_basins.csv",
              ["sample", "basin", "s_best", "chi2_min", "limit_on", "limit_95"], basins)

    six = fits["six_udgs"]
    s_rec = six["reciprocal"].s_best
    write_csv(args.out / "velocities.csv",
              ["agc", "v_obs", "err_plus", "err_minus", "v_newton", "v_mond",
               "v_hmg_reciprocal", "v_hmg_outer", "v_lcdm_best", "v_lcdm_cosmological"],
              [[g.agc, g.v_obs, g.err_plus, g.err_minus, g.v_newton,
                f"{M.v_mond(g):.4f}", f"{M.v_hmg(g, s_rec):.4f}", f"{M.v_hmg(g, math.inf):.4f}",
                f"{M.v_cdm(g, six['f_best']):.4f}", f"{M.v_cdm(g, six['f_cosmo']):.4f}"] for g in full])
    write_csv(args.out / "cosmological_halo.csv",
              ["agc", "log10_mstar", "log10_mbar", "log10_mhalo", "f"],
              [[g.agc, f"{math.log10(g.m_star):.2f}", f"{math.log10(g.m_bar):.2f}",
                f"{math.log10(M.halo_of_stellar_mass(g.m_star)):.4f}",
                f"{M.halo_of_stellar_mass(g.m_star) / g.m_bar:.4f}"] for g in full])
    write_table_rows(args.out / "model_comparison_rows.tex", six)
    print(f"written: {args.out}")


TABLE_LABELS = {
    "MOND": r"MOND (MLS, $a_0$ fixed)",
    "LCDM cosmological halo": r"$\Lambda$CDM, cosmological halo",
    "HMG outer basin": "HMG asymptotic",
    "LCDM best fit": r"$\Lambda$CDM, best fit",
    "Newton": "Newton",
    "HMG reciprocal basin": r"\textbf{HMG reciprocal}",
}


def table_note(model: str, value: float) -> str:
    if model == "LCDM cosmological halo":
        return rf"$f\simeq{value:.0f}$"
    if model == "LCDM best fit":
        return rf"$f\simeq{value:.1g}$ (unphysical)"
    if model == "HMG outer basin":
        return r"$s\ge1$"
    if model == "HMG reciprocal basin":
        return r"$s<1$"
    return "---"


def write_table_rows(path: Path, fit: dict) -> None:
    """Body of Table 1: chi2 to one decimal, chi2_nu to one decimal above 10 and two below."""
    lines = []
    for model, k, chi2, _, value in fit["models"]:
        chi2_nu = chi2 / (fit["n"] - k)
        cells = [f"${chi2:.1f}$", f"${chi2_nu:.1f}$" if chi2_nu >= 10.0 else f"${chi2_nu:.2f}$"]
        if model == "HMG reciprocal basin":
            cells = [c.replace("$", "$\\mathbf{", 1)[:-1] + "}$" for c in cells]
        lines.append(" & ".join([TABLE_LABELS[model], *cells, table_note(model, value)]) + r" \\")
    with open(path, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
