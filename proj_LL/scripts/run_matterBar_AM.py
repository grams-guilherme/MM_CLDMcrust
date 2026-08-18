#!/usr/bin/env python3
"""Homogeneous SNM/PNM meta-model EoS for the LL1-4 forces.

Runs code_MM/main/matterBarT0MMMain.f95 (via matterBarT0MM_write_AM) for each
model in scripts/models_LL.json, once at d_nuc=0.0 (symmetric nuclear matter,
SNM) and once at d_nuc=1.0 (pure neutron matter, PNM), and collects E/A,
pressure and cs^2 vs baryon density into results/matterBar/<model>-<SNM|PNM>.dat.

d_nuc and the density-grid step are hardcoded in matterBarT0MMMain.f95 (no
input-file control exists for them), so this driver temporarily edits that one
file, rebuilds, runs, and restores the original file afterwards -- the same
backup/restore discipline run_cldm_fit.py already uses for the .in files. The
Fortran sources end up byte-identical to how they started; nothing is
permanently modified.

Usage
-----
    python3 scripts/run_matterBar_AM.py                 # LL1-4, SNM+PNM
    python3 scripts/run_matterBar_AM.py LL1 LL2
"""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_cldm_fit import mm_line  # noqa: E402  (reuse the NEP -> integer encoding)

PROJ = Path(__file__).resolve().parent.parent
CODE = PROJ / "code_MM"
MAIN_F95 = CODE / "main" / "matterBarT0MMMain.f95"
IO_F95 = CODE / "sources" / "matterBar" / "matterBarT0MMIo.f95"
MM_IN = CODE / "inputs" / "matterBarT0MM.in"
BINARY = CODE / "bin" / "matterBarT0MMMain.e"
OUTDIR = CODE / "res-v0.20" / "matterBarT0MM"
MODELS_JSON = PROJ / "scripts" / "models_LL.json"
RESULTS = PROJ / "results" / "matterBar"

import json  # noqa: E402

# density grid: reach down near 1e-4 fm^-3 and stop a bit past 0.1 fm^-3,
# well inside the common_nden=1000 iteration cap (0.101/1.5e-4 ~ 674 steps)
N_STEP = 1.5e-4
N_MAX = 0.101

D_NUC = {"SNM": 0.0, "PNM": 1.0}


def d_nuc_tag(d_nuc: float) -> str:
    """Reproduce matterBarT0MM_setup_fname's '-dnXX' suffix."""
    idn = round(d_nuc * 10.0)
    return f"-dn0{idn}" if -10 < idn < 10 else f"-dn{idn:02d}"


def patch_main(d_nuc: float, main_backup: Path, io_backup: Path) -> None:
    """Re-derive both files from their pristine backups, then apply this run's edits."""
    text = main_backup.read_text()
    text, n1 = re.subn(r"d_nuc = 0\.5", f"d_nuc = {d_nuc:.1f}", text, count=1)
    if n1 != 1:
        raise RuntimeError(f"unexpected match count in {MAIN_F95}: {n1}")
    MAIN_F95.write_text(text)

    text = io_backup.read_text()
    text, n2 = re.subn(r"n_step = nsat / 100\._pr",
                        f"n_step = {N_STEP:.1e}_pr", text, count=1)
    text, n3 = re.subn(r"if \(den%n_nuc\.gt\.1\.5\) exit",
                        f"if (den%n_nuc.gt.{N_MAX:.3f}_pr) exit", text, count=1)
    if (n2, n3) != (1, 1):
        raise RuntimeError(f"unexpected match counts in {IO_F95}: {(n2, n3)}")
    IO_F95.write_text(text)


def build() -> None:
    subprocess.run(["make", "bin/matterBarT0MMMain.e"], cwd=CODE, check=True,
                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT)


def run() -> None:
    subprocess.run([str(BINARY)], cwd=CODE, check=True,
                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT)


def main(argv: list[str] | None = None) -> int:
    cfg = json.loads(MODELS_JSON.read_text())
    known = [k for k in cfg["models"] if not k.startswith("_")]

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("models", nargs="*", default=None,
                    help=f"models to run (default: LL1-4). known: {', '.join(known)}")
    args = ap.parse_args(argv)

    models = args.models or [m for m in known if m.startswith("LL")]
    unknown = [m for m in models if m not in cfg["models"]]
    if unknown:
        ap.error(f"unknown model(s): {', '.join(unknown)} (known: {', '.join(known)})")

    RESULTS.mkdir(parents=True, exist_ok=True)

    main_backup = MAIN_F95.with_suffix(".f95.bak")
    io_backup = IO_F95.with_suffix(".f95.bak")
    mmin_backup = MM_IN.with_suffix(".in.bak")
    shutil.copy2(MAIN_F95, main_backup)
    shutil.copy2(IO_F95, io_backup)
    shutil.copy2(MM_IN, mmin_backup)

    try:
        for name in models:
            model = cfg["models"][name]
            line = mm_line(cfg["mm_type"], model)
            lines = MM_IN.read_text().splitlines(keepends=True)
            lines[0] = line + "\n"
            MM_IN.write_text("".join(lines))
            print(f"\n=== {name} : {model.get('label', '')}")
            print(f"    matterBarT0MM.in : {line}")

            for tag, d_nuc in D_NUC.items():
                patch_main(d_nuc, main_backup, io_backup)
                build()
                run()

                src = OUTDIR / f"{cfg['mm_type']}{d_nuc_tag(d_nuc)}-thermo-nuc-ord3.dat"
                if not src.is_file():
                    raise RuntimeError(f"expected output not found: {src}")
                dst = RESULTS / f"{name}-{tag}-thermo-nuc-ord3.dat"
                shutil.copy2(src, dst)
                print(f"    {tag} (d_nuc={d_nuc}) -> {dst.relative_to(PROJ)}")
    finally:
        shutil.copy2(main_backup, MAIN_F95)
        shutil.copy2(io_backup, IO_F95)
        shutil.copy2(mmin_backup, MM_IN)
        main_backup.unlink()
        io_backup.unlink()
        mmin_backup.unlink()
        build()  # leave bin/matterBarT0MMMain.e matching the restored source
        print("\nFortran source and binary restored to original state.")

    return 0


if __name__ == "__main__":
    sys.exit(main())
