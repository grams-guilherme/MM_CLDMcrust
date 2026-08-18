#!/usr/bin/env python3
"""Crust-property plots for LL1-4 vs SLy5, in the style of EPJA 58:56 Figs. 5 and 8.

Reads results/neutron_star/crust-<model>-FS4-Etot.dat (produced by
run_neutron_star.py) and draws, against nB from 1e-5 fm-3 up to the crust-core
transition of each model:

  fig5-like : E/A - m_n (the e_beta of the paper), pressure,
              u = V_cl/V_WS  (log-log, style of Fig. 5)
  fig8-like : A_cl, Z_cl                                            (log-x, style of Fig. 8)
  ngas      : neutron-gas density n_g                               (log-log)

V_cl is not in the crust table and is rebuilt as Acl/ncl (fm^3); u = V_cl/V_WS.
E/A - m_n is read directly off the crust table's "E/A-m_n(MeV)" column, which
run_neutron_star.py takes from the Fortran's crust(7,:) = e2a_tot field -- see
that script's module docstring and results/neutron_star/README.md for why (an
earlier version of this pair of scripts reconstructed E/A from a GR mass-energy
density field that turned out to carry a real discontinuity).

Usage
-----
    python3 scripts/plot_crust.py
    python3 scripts/plot_crust.py --models LL1 LL2 LL3 LL4 SLy5
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

PROJ = Path(__file__).resolve().parent.parent
NS_RESULTS = PROJ / "results" / "neutron_star"
PLOTS = PROJ / "plots"

COLUMNS = ("nB", "Acl", "Zcl", "ncl", "Ye", "ng", "VWS", "e2a", "P", "cs2")

COLORS = {
    "LL1": "#1f77b4", "LL2": "#2ca02c", "LL3": "#d62728",
    "LL4": "#9467bd", "SLy5": "#7f7f7f",
}
STYLES = {
    "LL1": "-", "LL2": "-", "LL3": "-", "LL4": "-", "SLy5": "--",
}


def load_crust(model: str, fs_model: str = "FS4", fit_tag: str = "Etot") -> dict:
    path = NS_RESULTS / f"crust-{model}-{fs_model}-{fit_tag}.dat"
    if not path.is_file():
        raise SystemExit(f"{path} not found -- run scripts/run_neutron_star.py {model} first")
    raw = np.loadtxt(path)
    data = {c: raw[:, i] for i, c in enumerate(COLUMNS)}
    data["Vcl"] = data["Acl"] / data["ncl"]          # fm^3
    data["u"] = data["Vcl"] / data["VWS"]
    return data


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--models", nargs="+",
                    default=["LL1", "LL2", "LL3", "LL4", "SLy5"])
    ap.add_argument("--fs-model", default="FS4")
    ap.add_argument("--fit-tag", default="Etot")
    ap.add_argument("--nb-min", type=float, default=1e-5)
    ap.add_argument("--out-prefix", default="crust_LL_SLy5")
    args = ap.parse_args(argv)

    PLOTS.mkdir(parents=True, exist_ok=True)
    crusts = {m: load_crust(m, args.fs_model, args.fit_tag) for m in args.models}

    def clip(d):
        return d["nB"] >= args.nb_min

    def masked(d, key, mask):
        """Values for a log-scale axis: outside the plot range or <=0 -> NaN.

        A handful of points right at the crust-core transition have slightly
        negative P and cs2 (the CLDM solver losing precision as the cluster
        approaches the spinodal); left in, they read on a log axis as a plunge
        toward -inf instead of the gap they actually are.
        """
        return np.where(mask & (d[key] > 0), d[key], np.nan)

    # ------------------------------------------------------------------
    # Fig. 5 - like: e_beta, P, u
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(3, 1, figsize=(6, 11), sharex=True)
    ax_e, ax_p, ax_u = axes

    for m, d in crusts.items():
        mask = clip(d)
        style = dict(color=COLORS.get(m, None), ls=STYLES.get(m, "-"), label=m)
        ax_e.plot(d["nB"][mask], d["e2a"][mask], **style)
        ax_p.plot(d["nB"], masked(d, "P", mask), **style)
        ax_u.plot(d["nB"], masked(d, "u", mask), **style)

    ax_e.set_ylabel(r"$E/A - m_n$ (MeV)")
    ax_p.set_ylabel(r"$P$ (MeV fm$^{-3}$)")
    ax_p.set_yscale("log")
    ax_u.set_ylabel(r"$u = V_{cl}/V_{WS}$")
    ax_u.set_yscale("log")
    ax_u.set_xlabel(r"$n_B$ (fm$^{-3}$)")
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlim(args.nb_min, 0.1)
        ax.grid(alpha=0.3)
    ax_e.legend(ncol=len(crusts), fontsize=9, loc="upper left")
    fig.suptitle("Crust EoS: LL1-LL4 vs SLy5 (cf. EPJA 58:56 Fig. 5)")
    fig.tight_layout()
    out1 = PLOTS / f"{args.out_prefix}-eos.png"
    fig.savefig(out1, dpi=150)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig. 8 - like: A_cl, Z_cl, plus n_gas
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(3, 1, figsize=(6, 11), sharex=True)
    ax_a, ax_z, ax_ng = axes

    for m, d in crusts.items():
        mask = clip(d)
        style = dict(color=COLORS.get(m, None), ls=STYLES.get(m, "-"), label=m)
        ax_a.plot(d["nB"], masked(d, "Acl", mask), **style)
        ax_z.plot(d["nB"], masked(d, "Zcl", mask), **style)
        ax_ng.plot(d["nB"], masked(d, "ng", mask), **style)

    ax_a.set_ylabel(r"$A_{cl}$")
    ax_a.set_yscale("log")
    ax_a.set_ylim(top=1000)
    ax_z.set_ylabel(r"$Z_{cl}$")
    ax_z.set_ylim(bottom=20, top=80)
    ax_ng.set_ylabel(r"$n_g$ (fm$^{-3}$)")
    ax_ng.set_yscale("log")
    ax_ng.set_xlabel(r"$n_B$ (fm$^{-3}$)")
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlim(args.nb_min, 0.1)
        ax.grid(alpha=0.3)
    ax_a.legend(ncol=len(crusts), fontsize=9, loc="upper left")
    fig.suptitle("Cluster composition: LL1-LL4 vs SLy5 (cf. EPJA 58:56 Fig. 8)")
    fig.tight_layout()
    out2 = PLOTS / f"{args.out_prefix}-composition.png"
    fig.savefig(out2, dpi=150)
    plt.close(fig)

    print(f"written: {out1.relative_to(PROJ)}")
    print(f"written: {out2.relative_to(PROJ)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
