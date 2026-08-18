#!/usr/bin/env python3
"""SNM/PNM homogeneous-matter plots for LL1-4, styled after plot_crust.py.

Reads results/matterBar/<model>-<SNM|PNM>-thermo-nuc-ord3.dat (produced by
run_matterBar_AM.py) and draws E/A, pressure and cs^2 vs baryon density nB,
from ~1e-4 to 0.1 fm^-3, one 2-column figure (SNM | PNM) per quantity.

Usage
-----
    python3 scripts/plot_matterBar_AM.py
    python3 scripts/plot_matterBar_AM.py --models LL1 LL2 LL3 LL4
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

PROJ = Path(__file__).resolve().parent.parent
RESULTS = PROJ / "results" / "matterBar"
PLOTS = PROJ / "plots"

# columns of *-thermo-nuc-ord3.dat, cf. matterBarT0MM_write_AM
COLUMNS = ("iden", "n_nsat", "nB", "d_nuc", "rhoB", "e2a", "nu_n", "nu_p", "P", "K", "cs2")

COLORS = {"LL1": "#1f77b4", "LL2": "#2ca02c", "LL3": "#d62728", "LL4": "#9467bd"}

MATTER_LABEL = {"SNM": "symmetric nuclear matter (d_nuc=0)",
                "PNM": "pure neutron matter (d_nuc=1)"}


def load(model: str, tag: str) -> dict:
    path = RESULTS / f"{model}-{tag}-thermo-nuc-ord3.dat"
    if not path.is_file():
        raise SystemExit(f"{path} not found -- run scripts/run_matterBar_AM.py first")
    raw = np.loadtxt(path, skiprows=2)
    return {c: raw[:, i] for i, c in enumerate(COLUMNS)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--models", nargs="+", default=["LL1", "LL2", "LL3", "LL4"])
    ap.add_argument("--nb-min", type=float, default=1e-4)
    ap.add_argument("--nb-max", type=float, default=0.1)
    ap.add_argument("--out-prefix", default="matterBar_AM_LL")
    args = ap.parse_args(argv)

    PLOTS.mkdir(parents=True, exist_ok=True)
    data = {m: {tag: load(m, tag) for tag in MATTER_LABEL} for m in args.models}

    # linear y-axes throughout: P and cs2 both go negative below saturation
    # for SNM in this density range (nsat ~ 0.156 fm^-3), so log-y would hide it
    quantities = (
        ("e2a", "E/A  [MeV]"),
        ("P", "P  [MeV fm$^{-3}$]"),
        ("cs2", r"$c_s^2/c^2$"),
    )

    for key, ylabel in quantities:
        fig, axes = plt.subplots(1, 2, figsize=(9, 4), sharex=True)
        for ax, tag in zip(axes, MATTER_LABEL):
            for m in args.models:
                d = data[m][tag]
                mask = (d["nB"] >= args.nb_min) & (d["nB"] <= args.nb_max)
                ax.plot(d["nB"][mask], d[key][mask], "-", color=COLORS[m], label=m)
            ax.axhline(0.0, color="black", lw=0.6)
            ax.set_xscale("log")
            ax.set_xlim(args.nb_min, args.nb_max)
            ax.set_xlabel(r"$n_B$  [fm$^{-3}$]")
            ax.set_title(MATTER_LABEL[tag])
            ax.grid(alpha=0.3)
        axes[0].set_ylabel(ylabel)
        axes[0].legend(fontsize=8)
        fig.suptitle(f"Meta-model homogeneous matter: {ylabel.split('[')[0].strip()}")
        fig.tight_layout()
        out = PLOTS / f"{args.out_prefix}-{key}.png"
        fig.savefig(out, dpi=150)
        plt.close(fig)
        print(f"written: {out.relative_to(PROJ)}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
