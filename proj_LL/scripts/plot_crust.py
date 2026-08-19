#!/usr/bin/env python3
"""Crust-property plots for LL1-4 vs SLy5, in the style of EPJA 58:56 Figs. 5 and 8.

Reads results/neutron_star/crust-<model>-FS4-Etot.dat (produced by
run_neutron_star.py) and draws, against nB from 1e-5 fm-3 up to the crust-core
transition of each model, three separate figures:

  eos          : E/A - m_n (the e_beta of the paper) and pressure   (log-log)
  u-ngas       : u = V_cl/V_WS and the neutron-gas density n_g      (log-log)
  composition  : A_cl and Z_cl                                      (log-x)

each with a thin vertical marker at every model's outer-inner (neutron drip)
transition, colored to match that model's curve and running from the bottom
of the panel up to just above the curve at that density -- as in EPJA 58:56,
not full-height gridlines.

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
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

PROJ = Path(__file__).resolve().parent.parent
NS_RESULTS = PROJ / "results" / "neutron_star"
PLOTS = PROJ / "plots"

COLUMNS = ("nB", "Acl", "Zcl", "ncl", "Ye", "ng", "VWS", "e2a", "P", "cs2")

# Perceptually-uniform, colorblind- and grayscale-safe sequence for the L=44..92
# MeV sweep (viridis, sampled away from the washed-out ends), plus a neutral
# black dashed reference for SLy5 -- standard PRC-figure practice for an
# ordered parameter series.
_VIRIDIS = plt.cm.viridis(np.linspace(0.12, 0.85, 4))
COLORS = {
    "LL1": _VIRIDIS[0], "LL2": _VIRIDIS[1], "LL3": _VIRIDIS[2], "LL4": _VIRIDIS[3],
    "SLy5": "black",
}
STYLES = {
    "LL1": "-", "LL2": "-", "LL3": "-", "LL4": "-", "SLy5": "--",
}

RE_NB_DRIP = re.compile(r"#\s*nB_drip\s*=\s*([-\d.EeDd+]+)")


def load_crust(model: str, fs_model: str = "FS4", fit_tag: str = "Etot") -> dict:
    path = NS_RESULTS / f"crust-{model}-{fs_model}-{fit_tag}.dat"
    if not path.is_file():
        raise SystemExit(f"{path} not found -- run scripts/run_neutron_star.py {model} first")
    raw = np.loadtxt(path)
    data = {c: raw[:, i] for i, c in enumerate(COLUMNS)}
    data["Vcl"] = data["Acl"] / data["ncl"]          # fm^3
    data["u"] = data["Vcl"] / data["VWS"]
    data["nB_drip"] = None
    for line in path.read_text().splitlines():
        m = RE_NB_DRIP.search(line)
        if m:
            data["nB_drip"] = float(m.group(1).replace("D", "E").replace("d", "e"))
            break
    return data


def add_drip_markers(ax, crusts: dict, key: str, mask_fn, log: bool = True) -> None:
    """Short vertical marker at each model's neutron-drip nB, up to just above
    that model's curve there -- not a full-height gridline."""
    ymin, ymax = ax.get_ylim()
    for m, d in crusts.items():
        x = d["nB_drip"]
        if x is None:
            continue
        mask = mask_fn(d) & (d[key] > 0)
        if not mask.any():
            continue
        y = np.interp(x, d["nB"][mask], d[key][mask])
        top = y * 1.8 if log else y + 0.08 * (ymax - ymin)
        top = min(top, ymax) if not log else top
        ax.plot([x, x], [ymin, top], color=COLORS.get(m, "gray"),
                lw=1.1, ls=":", alpha=0.85, zorder=0)
    ax.set_ylim(ymin, ymax)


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

    def style(m):
        return dict(color=COLORS.get(m, None), ls=STYLES.get(m, "-"), label=m, lw=1.8)

    outputs = []

    # ------------------------------------------------------------------
    # eos: e_beta, P
    # ------------------------------------------------------------------
    fig, (ax_e, ax_p) = plt.subplots(2, 1, figsize=(6, 7.5), sharex=True)
    for m, d in crusts.items():
        mask = clip(d)
        ax_e.plot(d["nB"][mask], d["e2a"][mask], **style(m))
        ax_p.plot(d["nB"], masked(d, "P", mask), **style(m))
    ax_e.set_ylabel(r"$E/A - m_n$ (MeV)")
    ax_p.set_ylabel(r"$P$ (MeV fm$^{-3}$)")
    ax_p.set_yscale("log")
    ax_p.set_xlabel(r"$n_B$ (fm$^{-3}$)")
    for ax in (ax_e, ax_p):
        ax.set_xscale("log")
        ax.set_xlim(args.nb_min, 0.1)
        ax.grid(alpha=0.3)
    add_drip_markers(ax_e, crusts, "e2a", clip, log=False)
    add_drip_markers(ax_p, crusts, "P", clip, log=True)
    ax_e.legend(ncol=len(crusts), fontsize=9, loc="upper left")
    fig.tight_layout()
    out = PLOTS / f"{args.out_prefix}-eos.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    outputs.append(out)

    # ------------------------------------------------------------------
    # u = V_cl/V_WS, n_gas
    # ------------------------------------------------------------------
    fig, (ax_u, ax_ng) = plt.subplots(2, 1, figsize=(6, 7.5), sharex=True)
    for m, d in crusts.items():
        mask = clip(d)
        ax_u.plot(d["nB"], masked(d, "u", mask), **style(m))
        ax_ng.plot(d["nB"], masked(d, "ng", mask), **style(m))
    ax_u.set_ylabel(r"$u = V_{cl}/V_{WS}$")
    ax_u.set_yscale("log")
    ax_ng.set_ylabel(r"$n_g$ (fm$^{-3}$)")
    ax_ng.set_yscale("log")
    ax_ng.set_xlabel(r"$n_B$ (fm$^{-3}$)")
    for ax in (ax_u, ax_ng):
        ax.set_xscale("log")
        ax.set_xlim(args.nb_min, 0.1)
        ax.grid(alpha=0.3)
    add_drip_markers(ax_u, crusts, "u", clip, log=True)
    add_drip_markers(ax_ng, crusts, "ng", clip, log=True)
    ax_u.legend(ncol=len(crusts), fontsize=9, loc="upper left")
    fig.tight_layout()
    out = PLOTS / f"{args.out_prefix}-u-ngas.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    outputs.append(out)

    # ------------------------------------------------------------------
    # composition: A_cl, Z_cl
    # ------------------------------------------------------------------
    fig, (ax_a, ax_z) = plt.subplots(2, 1, figsize=(6, 7.5), sharex=True)
    for m, d in crusts.items():
        mask = clip(d)
        ax_a.plot(d["nB"], masked(d, "Acl", mask), **style(m))
        ax_z.plot(d["nB"], masked(d, "Zcl", mask), **style(m))
    ax_a.set_ylabel(r"$A_{cl}$")
    ax_a.set_yscale("log")
    ax_a.set_ylim(top=1000)
    ax_z.set_ylabel(r"$Z_{cl}$")
    ax_z.set_ylim(bottom=20, top=80)
    ax_z.set_xlabel(r"$n_B$ (fm$^{-3}$)")
    for ax in (ax_a, ax_z):
        ax.set_xscale("log")
        ax.set_xlim(args.nb_min, 0.1)
        ax.grid(alpha=0.3)
    add_drip_markers(ax_a, crusts, "Acl", clip, log=True)
    add_drip_markers(ax_z, crusts, "Zcl", clip, log=False)
    ax_a.legend(ncol=len(crusts), fontsize=9, loc="upper left")
    fig.tight_layout()
    out = PLOTS / f"{args.out_prefix}-composition.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    outputs.append(out)

    for out in outputs:
        print(f"written: {out.relative_to(PROJ)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
