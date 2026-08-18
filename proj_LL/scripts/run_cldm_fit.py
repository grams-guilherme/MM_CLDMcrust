#!/usr/bin/env python3
"""Systematic CLDM finite-size (FS) fits for a series of meta-model NEP sets.

For every model listed in scripts/models_LL.json this driver

  1. encodes the nuclear empirical parameters (NEP) into the integer format of
     code_MM/inputs/matterBarT0MM.in and writes them on its first line,
  2. sets  force = "<model>"  in code_MM/inputs/nucleusCLDM.in,
  3. makes sure code_MM/inputs/FSparameters/paramFit<Fit>-<model>-FS<n>.in
     exists (a still unfitted model has no such file: it is seeded with the
     scaling factors all equal to 1, which is what the Fortran fit uses as its
     starting point anyway -- see nucleusCLDMFit_read_inputs),
  4. runs ./bin/nucleusCLDMFitMain.e and parses the optimized scaling factors
     and the residuals dE and dE/A out of its output,
  5. stores the optimized factors in the FSparameters file so that the crust /
     neutron-star codes can use the model afterwards.

The Fortran sources are never modified.  The original input files are restored
when the run finishes (also on error or Ctrl-C).

Usage
-----
    python3 scripts/run_cldm_fit.py                 # all LL models, FS4/Ett
    python3 scripts/run_cldm_fit.py LL1 LL2         # a subset
    python3 scripts/run_cldm_fit.py --fs-model FS3 --fit E2A
    python3 scripts/run_cldm_fit.py SLy4 --no-save  # validation, keep inputs
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

# --------------------------------------------------------------------------
# layout
# --------------------------------------------------------------------------

PROJ = Path(__file__).resolve().parent.parent
CODE = PROJ / "code_MM"
BINARY = CODE / "bin" / "nucleusCLDMFitMain.e"
MM_IN = CODE / "inputs" / "matterBarT0MM.in"
CLDM_IN = CODE / "inputs" / "nucleusCLDM.in"
FS_DIR = CODE / "inputs" / "FSparameters"
MODELS_JSON = PROJ / "scripts" / "models_LL.json"
RESULTS = PROJ / "results" / "cldm_fit"

# --------------------------------------------------------------------------
# NEP <-> integer encoding of inputs/matterBarT0MM.in
# (multipliers taken from matterBarT0All_convert_MM, matterBarT0AllCoef.f95)
# --------------------------------------------------------------------------

NEP_FIELDS = (
    ("Esat", -100.0),    #  1  saturation energy   (given negative, e.g. -16.2)
    ("nsat", 10000.0),   #  2  saturation density
    ("Ksat", 10.0),      #  3
    ("Qsat", 10.0),      #  4
    ("Zsat", 1.0),       #  5
    ("Esym", 100.0),     #  6
    ("Lsym", 100.0),     #  7
    ("Ksym", 10.0),      #  8
    ("Qsym", 1.0),       #  9
    ("Zsym", 1.0),       # 10
    ("ms", 10000.0),     # 11  m*_sat / m
    ("dm", 10000.0),     # 12  effective-mass splitting
    ("Esym4", 100.0),    # 13
    ("Lsym4", 100.0),    # 14
    ("Ksym4", 10.0),     # 15
    ("Qsym4", 1.0),      # 16
    ("Zsym4", 1.0),      # 17
    ("bsat", 100.0),     # 18  LDC parameter b_sat
    ("bsym", 100.0),     # 19  LDC parameter b_sym
)

# order of the 8 scaling factors of the FS terms, cf. nucleusCLDM_setup_coef
FS_PARAM_NAMES = (
    "Ccoul", "Csurf_sat", "Csurf_sym", "Ccurv_sat", "Cbeta",
    "Cpair", "Cpair_sym", "Cwig",
)
# number of factors actually varied by the Gauss-Newton fit, per FS model
FS_NVAR = {"FS1": 3, "FS2": 3, "FS3": 5, "FS4": 5}
# name of the fit inside the FSparameters file names, cf. nucleusCLDM_read_inputs
FIT_TAG = {"std": "std", "Ett": "Etot", "E2A": "E2A"}


def encode_nep(model: dict) -> list[int]:
    """Turn the NEP given in physical units into the 19 integers of the input."""
    out = []
    for name, mult in NEP_FIELDS:
        if name not in model:
            raise KeyError(f"missing NEP '{name}'")
        out.append(int(round(mult * float(model[name]))))
    return out


def mm_line(mm_type: str, model: dict) -> str:
    ints = encode_nep(model)
    return mm_type + " " + " ".join(f"{v:6d}" for v in ints)


# --------------------------------------------------------------------------
# input files
# --------------------------------------------------------------------------


def write_mm_input(mm_type: str, model: dict) -> str:
    """Replace the first line of matterBarT0MM.in, keep the rest untouched."""
    lines = MM_IN.read_text().splitlines(keepends=True)
    line = mm_line(mm_type, model)
    lines[0] = line + "\n"
    MM_IN.write_text("".join(lines))
    return line


def write_cldm_input(force: str, fs_model: str, fit: str,
                     solve: str = "y", eCLDM: str = "n") -> None:
    """Rewrite the &nml_finiteSize namelist of nucleusCLDM.in."""
    CLDM_IN.write_text(
        "&nml_finiteSize\n"
        f'  model  = "{fs_model}",\n'
        f'  fit    = "{fit}",\n'
        f'  solve  = "{solve}",\n'
        f'  eCLDM  = "{eCLDM}",\n'
        f'  force  = "{force}"/\n'
    )


def fs_param_path(force: str, fs_model: str, fit: str) -> Path:
    return FS_DIR / f"paramFit{FIT_TAG[fit]}-{force}-FS{fs_model[-1]}.in"


def seed_fs_param_file(path: Path) -> bool:
    """Make sure the FS parameter file exists and is readable.

    nucleusCLDM_read_inputs reads this file unconditionally when fit /= "std",
    so a model that has never been fitted yet makes the code stop.  The values
    read there are irrelevant for the fit itself (nucleusCLDMFit_read_inputs
    resets all scaling factors to 1 before the Gauss-Newton iterations), so
    seeding the file with ones is enough.  Returns True when it had to write.
    """
    if path.is_file():
        try:
            values = [float(x) for x in path.read_text().split()[: len(FS_PARAM_NAMES)]]
        except ValueError:
            values = []
        if len(values) == len(FS_PARAM_NAMES):
            return False
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f"{1.0:10.5f}" for _ in FS_PARAM_NAMES) + "\n")
    return True


def save_fs_param_file(path: Path, fs_param: list[float]) -> None:
    path.write_text("".join(f"{v:10.5f}" for v in fs_param) + "\n")


# --------------------------------------------------------------------------
# run + parse
# --------------------------------------------------------------------------

RE_CHI_E2A = re.compile(r"^\s*final chi e2\s+([-\d.EeDd+]+)")
RE_CHI_E = re.compile(r"^\s*final chi E\s+([-\d.EeDd+]+)")
RE_COEF = re.compile(r"^\s*final coef\s+(.*)$")
RE_CHIN = re.compile(r"^\s*chiN\s*:\s*([-\d.EeDd+]+)")


def fortran_float(text: str) -> float:
    return float(text.replace("D", "E").replace("d", "e"))


def run_fit(log_path: Path) -> dict:
    """Run the Fortran fit in code_MM/, tee its output, return parsed results.

    The code is very verbose (~10 MB per fit, one block per nucleus and per
    Gauss-Newton iteration), so the log is stored gzipped.
    """
    started = time.time()
    with subprocess.Popen(
        [str(BINARY)], cwd=CODE, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, text=True, bufsize=1,
    ) as proc, gzip.open(log_path, "wt") as log:
        res: dict = {}
        for line in proc.stdout:
            log.write(line)
            m = RE_CHIN.match(line)
            if m:
                res["nData"] = int(fortran_float(m.group(1)))
            m = RE_CHI_E2A.match(line)
            if m:
                res["dE2A"] = fortran_float(m.group(1))
            m = RE_CHI_E.match(line)
            if m:
                res["dE"] = fortran_float(m.group(1))
            m = RE_COEF.match(line)
            if m:
                res["fs_param"] = [fortran_float(x) for x in m.group(1).split()]
        rc = proc.wait()
    res["returncode"] = rc
    res["walltime"] = time.time() - started
    return res


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    cfg = json.loads(MODELS_JSON.read_text())
    known = [k for k in cfg["models"] if not k.startswith("_")]

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("models", nargs="*", default=None,
                    help=f"models to fit (default: LL*). known: {', '.join(known)}")
    ap.add_argument("--fs-model", default="FS4", choices=sorted(FS_NVAR),
                    help="finite-size model (default: FS4)")
    ap.add_argument("--fit", default="Ett", choices=sorted(FIT_TAG),
                    help="loss function: Ett = dE, E2A = dE/A (default: Ett)")
    ap.add_argument("--solve", default="y", choices=["y", "n"],
                    help="solve Pcl = 0 (default: y)")
    ap.add_argument("--eCLDM", default="n", choices=["y", "n"],
                    help="use the eCLDM aSurf term (default: n)")
    ap.add_argument("--tag", default=None,
                    help="suffix for the result files (default: <FS>-<fit>)")
    ap.add_argument("--no-save", action="store_true",
                    help="do not store the fitted factors in inputs/FSparameters")
    ap.add_argument("--keep-inputs", action="store_true",
                    help="leave matterBarT0MM.in / nucleusCLDM.in set to the last "
                         "model instead of restoring them (handy before a crust run)")
    ap.add_argument("--dry-run", action="store_true",
                    help="only show the input files that would be written")
    args = ap.parse_args(argv)

    models = args.models or [m for m in known if m.startswith("LL")]
    unknown = [m for m in models if m not in cfg["models"]]
    if unknown:
        ap.error(f"unknown model(s): {', '.join(unknown)} (known: {', '.join(known)})")
    if not BINARY.is_file():
        ap.error(f"{BINARY} not found -- build the Fortran code first (make)")

    tag = args.tag or f"{args.fs_model}-{args.fit}"
    nvar = FS_NVAR[args.fs_model]
    logdir = RESULTS / "logs"
    logdir.mkdir(parents=True, exist_ok=True)

    # keep the user's input files safe
    backups = {p: p.with_suffix(p.suffix + ".bak") for p in (MM_IN, CLDM_IN)}
    for src, dst in backups.items():
        shutil.copy2(src, dst)

    rows: list[dict] = []
    try:
        for name in models:
            model = cfg["models"][name]
            line = write_mm_input(cfg["mm_type"], model)
            write_cldm_input(name, args.fs_model, args.fit, args.solve, args.eCLDM)
            fs_file = fs_param_path(name, args.fs_model, args.fit)

            print(f"\n=== {name} : {model.get('label', '')}")
            print(f"    matterBarT0MM.in : {line}")
            print(f"    nucleusCLDM.in   : model={args.fs_model} fit={args.fit} "
                  f"solve={args.solve} eCLDM={args.eCLDM} force={name}")
            if args.dry_run:
                print(f"    FS parameters    : {fs_file.relative_to(CODE)}"
                      f"{'' if fs_file.is_file() else '  (absent -> would be seeded with 1.0)'}")
                continue

            if seed_fs_param_file(fs_file):
                print(f"    FS parameters    : seeded {fs_file.relative_to(CODE)} "
                      "with scaling factors = 1 (model not fitted yet)")

            log = logdir / f"{name}-{tag}.log.gz"
            res = run_fit(log)
            if res["returncode"] != 0 or "fs_param" not in res:
                print(f"    FAILED (rc={res['returncode']}), see {log}")
                rows.append({"model": name, "status": "failed", "log": str(log)})
                continue

            fs_param = res["fs_param"]
            print(f"    dE  = {res['dE']:8.4f} MeV     dE/A = {res['dE2A']:9.5f} MeV"
                  f"     ({res['nData']} nuclei, {res['walltime']:.0f} s)")
            print("    " + "  ".join(f"{n}={v:.5f}"
                                     for n, v in zip(FS_PARAM_NAMES, fs_param[:nvar])))

            if not args.no_save:
                save_fs_param_file(fs_file, fs_param)
                print(f"    saved -> {fs_file.relative_to(CODE)}")

            row = {
                "model": name, "label": model.get("label", ""),
                "fs_model": args.fs_model, "fit": args.fit,
                "status": "ok", "nData": res["nData"],
                "dE_MeV": res["dE"], "dE2A_MeV": res["dE2A"],
            }
            row.update({n: v for n, v in zip(FS_PARAM_NAMES, fs_param)})
            row.update({k: model[k] for k, _ in NEP_FIELDS})
            rows.append(row)
    finally:
        keep = args.keep_inputs and not args.dry_run
        for src, dst in backups.items():
            if not keep:
                shutil.copy2(dst, src)
            dst.unlink()
        if keep:
            print(f"\ninput files left set to {models[-1]} (--keep-inputs).")
        else:
            print("\ninput files restored.")

    if not rows or args.dry_run:
        return 0

    RESULTS.mkdir(parents=True, exist_ok=True)
    csv_path = RESULTS / f"summary-{tag}.csv"
    json_path = RESULTS / f"summary-{tag}.json"
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with csv_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    json_path.write_text(json.dumps(rows, indent=2) + "\n")

    ok = [r for r in rows if r.get("status") == "ok"]
    if ok:
        print(f"\n{args.fs_model} / {args.fit} fit summary")
        head = ["model"] + list(FS_PARAM_NAMES[:nvar]) + ["dE (MeV)", "dE/A (MeV)"]
        print("  " + "".join(f"{h:>12}" for h in head))
        for r in ok:
            cells = [r["model"]] + [f"{r[n]:.5f}" for n in FS_PARAM_NAMES[:nvar]]
            cells += [f"{r['dE_MeV']:.4f}", f"{r['dE2A_MeV']:.5f}"]
            print("  " + "".join(f"{c:>12}" for c in cells))
    print(f"\nwritten: {csv_path.relative_to(PROJ)}, {json_path.relative_to(PROJ)}")
    return 0 if len(ok) == len(rows) else 1


if __name__ == "__main__":
    sys.exit(main())
