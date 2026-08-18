#!/usr/bin/env python3
"""Systematic neutron-star / crust runs for the LL series of meta-model NEP sets.

For every model listed in scripts/models_LL.json this driver

  1. encodes the nuclear empirical parameters (NEP) into the integer format of
     code_MM/inputs/matterBarT0MM.in and writes them on its first line
     (exactly as scripts/run_cldm_fit.py does -- the encoder is imported from
     there so the two drivers can never drift apart),
  2. sets  force = "<model>"  in code_MM/inputs/neutronStar.in, together with
     the finite-size model / fit / solve flags, so that the run picks up the
     CLDM scaling factors fitted previously and stored in
     inputs/FSparameters/paramFit<Fit>-<model>-FS<n>.in,
  3. makes sure inputs/LowestBindingEnergy/nucBE-<model>.in exists.  The
     Fortran opens that file unconditionally; it holds "BE (MeV), A, Z" of the
     most bound nucleus and is used only as the mass offset
     massRef = m_n c^2 - BE.  For a model that has none, it is derived from the
     CLDM fit log (see nucbe_from_fit_log below),
  4. runs ./bin/neutronStarMain.e and stores its (gzipped) log,
  5. collects the crust table and writes
     results/neutron_star/crust-<model>-FS<n>-<Fit>.dat with the columns

         nB(fm-3), Acl, Zcl, ncl(fm-3), Ye, ng(fm-3), V_WS(fm^3),
         E/A-m_n(MeV), press(MeV/fm^3), vs/c**2

     up to (and including) the crust-core transition.  E/A and P come from
     unit 22's crust(7,:)/eos2(3,:), not the GR mass-energy density and
     pressure fields of unit 30 -- see the README for why,
  6. summarises the outer-inner crust (neutron drip) and crust-core
     transitions of all models in results/neutron_star/summary-*.csv/json.

The Fortran sources are never modified.  matterBarT0MM.in and neutronStar.in
are restored when the run finishes (also on error or Ctrl-C).

Usage
-----
    python3 scripts/run_neutron_star.py                # all LL models, FS4/Ett
    python3 scripts/run_neutron_star.py LL1 LL2        # a subset
    python3 scripts/run_neutron_star.py --fs-model FS3 --fit E2A
    python3 scripts/run_neutron_star.py --dry-run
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

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_cldm_fit import (  # noqa: E402  (path juggling has to come first)
    FIT_TAG,
    MM_IN,
    NEP_FIELDS,
    fortran_float,
    mm_line,
)

# --------------------------------------------------------------------------
# layout
# --------------------------------------------------------------------------

PROJ = Path(__file__).resolve().parent.parent
CODE = PROJ / "code_MM"
BINARY = CODE / "bin" / "neutronStarMain.e"
NS_IN = CODE / "inputs" / "neutronStar.in"
FS_DIR = CODE / "inputs" / "FSparameters"
BE_DIR = CODE / "inputs" / "LowestBindingEnergy"
MODELS_JSON = PROJ / "scripts" / "models_LL.json"
FIT_RESULTS = PROJ / "results" / "cldm_fit"
RESULTS = PROJ / "results" / "neutron_star"

# Where the crust table actually ends up.
#
# neutronStarIo.f95:545 opens unit 30 on res-v0.20/neutronStar-nucData/
# eos_GMSR_<force>.out, but neutronStar_compute_nseos (called afterwards)
# re-opens unit 30 on "GGeos.dat" (neutronStarCore.f95:173).  The first file is
# therefore closed empty and every later write(30,...) -- the two transition
# headers and the crust table of neutronStarIo.f95:655-693 -- lands in
# code_MM/GGeos.dat, appended after the 4-column debug dump that
# neutronStar_compute_nseos writes there itself.
#
# GGeos.dat is rewritten by every run and carries no model tag, so it is parsed
# and copied out right after each run.  It is kept only for cs2 (eos(4,:)),
# which exists nowhere else -- see CRUST22 below for why everything else is
# now sourced from unit 22 instead.
GGEOS = CODE / "GGeos.dat"

# Unit 22 -- opened at neutronStarIo.f95:542, named
# "<...>-Crust-<force>-FS<n>-Fit-<fit>.dat" -- carries almost the same table
# (same mesh, same i_cc cutoff, written in the same loop) but reads the crust
# energy directly off crustBeta%e2a_tot (crust(7,:)) and crustBeta%p_tot
# (eos2(3,:)) in native MeV/fm^3, rather than the GR mass-energy density and
# pressure fields eos(2:3,:) that unit 30 uses.  Those GR fields turned out to
# carry a real discontinuity -- see the note in the README -- so this file, not
# GGeos.dat, is the primary source for E/A and P.  Its name is truncated to
# "...-Crust-<force>   " by the character(len=6) bug documented in the README
# (bug #3), hence the glob.
CRUST_OUT = CODE / "res-v0.20" / "neutronStar-nucData"

# --------------------------------------------------------------------------
# inputs/LowestBindingEnergy/nucBE-<model>.in
# --------------------------------------------------------------------------

RE_AME = re.compile(r"^\s*AME data:\s+(\d+)\s+(\d+)\s+(\d+)\s+([-\d.EeDd+]+)")
RE_NUC = re.compile(r"^\s*nucleus:\s+([-\d.EeDd+]+)")


def nucbe_from_fit_log(log_path: Path) -> tuple[float, int, int]:
    """Return (BE/A in MeV, A, Z) of the most bound nucleus of a CLDM fit log.

    nucleusCLDMFitMain prints, for every nucleus of the AME table and every
    Gauss-Newton iteration, a block

        AME data:  <i>  <A>  <Z>  <E_exp>
          nucleus: <E_CLDM>  ...

    Keying on the nucleus index and letting later iterations overwrite earlier
    ones leaves the converged CLDM energies, from which BE/A = -E_CLDM / A.
    """
    energies: dict[int, tuple[int, int, float]] = {}
    pending: tuple[int, int, int] | None = None
    with gzip.open(log_path, "rt") as fh:
        for line in fh:
            m = RE_AME.match(line)
            if m:
                pending = (int(m.group(1)), int(m.group(2)), int(m.group(3)))
                continue
            m = RE_NUC.match(line)
            if m and pending is not None:
                energies[pending[0]] = (pending[1], pending[2],
                                        fortran_float(m.group(1)))
                pending = None
    if not energies:
        raise ValueError(f"no CLDM energies found in {log_path}")
    A, Z, E = max(energies.values(), key=lambda t: -t[2] / t[0])
    return -E / A, A, Z


def seed_nucbe_file(path: Path, model: str, tag: str) -> str | None:
    """Make sure nucBE-<model>.in exists.  Returns a note when it had to write."""
    if path.is_file():
        return None
    log = FIT_RESULTS / "logs" / f"{model}-{tag}.log.gz"
    if not log.is_file():
        raise SystemExit(
            f"{path} is missing and the CLDM fit log {log} is not there either.\n"
            f"Run scripts/run_cldm_fit.py {model} first, or write {path} by hand\n"
            f'as a single line "BE(MeV) A Z".'
        )
    be, A, Z = nucbe_from_fit_log(log)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"{be:.4f}  {float(A):.1f} {float(Z):.1f}\n")
    return f"seeded from {log.name}: BE/A = {be:.4f} MeV, A = {A}, Z = {Z}"


# --------------------------------------------------------------------------
# inputs/neutronStar.in
# --------------------------------------------------------------------------


def write_ns_input(force: str, fs_model: str, fit: str, solve: str,
                   flags: dict, init: dict, out: dict) -> None:
    """Rewrite neutronStar.in.  Only "force" changes from model to model."""
    NS_IN.write_text(
        "&nml_finiteSize\n"
        f'  model  = "{fs_model}",\n'
        f'  fit    = "{fit}",\n'
        f'  solve  = "{solve}",\n'
        f'  force  = "{force}"/\n'
        "\n"
        "&nml_neutronStar\n"
        f"  flag_dofixedZ = {flags['dofixedZ']},\n"
        f"  flag_doCrust  = {flags['doCrust']},\n"
        f"  init_Acl = {init['Acl']},\n"
        f"  init_ncl = {init['ncl']},\n"
        f"  init_Ye  = {init['Ye']},\n"
        f"  init_ng  = {init['ng']}/\n"
        "\n"
        "&nml_output\n"
        f'  LORENE  = "{out["LORENE"]}",\n'
        f'  OMNI    = "{out["OMNI"]}",\n'
        f'  COMPOSE = "{out["COMPOSE"]}",\n'
        f'  TOV     = "{out["TOV"]}"/\n'
    )


def write_mm_input(mm_type: str, model: dict) -> str:
    """Replace the first line of matterBarT0MM.in, keep the rest untouched."""
    lines = MM_IN.read_text().splitlines(keepends=True)
    line = mm_line(mm_type, model)
    lines[0] = line + "\n"
    MM_IN.write_text("".join(lines))
    return line


def fs_param_path(force: str, fs_model: str, fit: str) -> Path:
    return FS_DIR / f"paramFit{FIT_TAG[fit]}-{force}-FS{fs_model[-1]}.in"


# --------------------------------------------------------------------------
# run + collect
# --------------------------------------------------------------------------


def run_ns(log_path: Path) -> dict:
    started = time.time()
    with subprocess.Popen(
        [str(BINARY)], cwd=CODE, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, text=True, bufsize=1,
    ) as proc, gzip.open(log_path, "wt") as log:
        for line in proc.stdout:
            log.write(line)
        rc = proc.wait()
    return {"returncode": rc, "walltime": time.time() - started}


# Columns of unit 22, the crust file with reliable E/A and P (see CRUST22 above).
CRUST22_COLUMNS = ("nB", "Acl", "Zcl", "ncl", "Ye", "ng", "VWS",
                   "e2a", "P", "mu_cl_n", "mu_cl_p")

# Columns of GGeos.dat (unit 30) -- only cs2 is taken from here.
GGEOS_COLUMNS = ("nB", "Acl", "Zcl", "ncl", "Ye", "ng", "VWS",
                 "rho_g_cm3", "P_dyn_cm2", "cs2")

OUT_HEADER = ("#   nB(fm-3)          Acl          Zcl     ncl(fm-3)"
              "           Ye      ng(fm-3)   V_WS(fm^3)"
              " E/A-m_n(MeV)   P(MeV/fm^3)       vs/c**2")


def _read_fixed_width_table(path: Path, columns: tuple[str, ...]) -> list[dict]:
    rows = []
    for line in path.read_text().splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        fields = stripped.split()
        if len(fields) != len(columns):
            continue
        try:
            values = [fortran_float(x) for x in fields]
        except ValueError:
            continue
        rows.append(dict(zip(columns, values)))
    return rows


def read_crust_table(crust22_path: Path, ggeos_path: Path) -> list[dict]:
    """Build the crust table from unit 22 (E/A, P) plus GGeos.dat (cs2 only).

    Both files are written in the same "do inuc = 1, nDen" loop of
    neutronStar_write_nsEOS, cut at the same i_cc, so row i of one lines up
    with row i of the other; nB is cross-checked to be sure.
    """
    rows22 = _read_fixed_width_table(crust22_path, CRUST22_COLUMNS)
    rows30 = _read_fixed_width_table(ggeos_path, GGEOS_COLUMNS)
    if len(rows22) != len(rows30):
        raise SystemExit(
            f"row count mismatch: {crust22_path.name} has {len(rows22)}, "
            f"GGeos.dat has {len(rows30)} -- mesh out of sync, aborting"
        )
    rows = []
    for r22, r30 in zip(rows22, rows30):
        if abs(r22["nB"] - r30["nB"]) > 1e-6 * max(r22["nB"], 1e-12):
            raise SystemExit(f"nB mismatch between unit-22 and GGeos rows: "
                             f"{r22['nB']} vs {r30['nB']}")
        row = dict(r22)
        row["cs2"] = r30["cs2"]
        rows.append(row)
    return rows


RE_NB_INNER = re.compile(r"#\s*nB_inner\s*=\s*([-\d.EeDd+]+)")


def read_nb_drip(path: Path) -> float | None:
    """Read nB at the outer-inner crust transition off the Fortran's own header.

    neutronStarIo.f95:635-636/656 prints nBVec(uMEosBeta%i_drip) identically to
    both unit 22 and unit 30, i.e. the drip index the code itself settled on.
    Preferred over re-deriving it from the first row with ng > 0, which lands a
    couple of mesh points higher.  (The other numbers on that header line are
    mislabelled -- "rho" is e/A - m_n + BE in MeV per baryon and "mu_cl_n" is nB
    again -- so only nB_inner is taken from here.)
    """
    for line in path.read_text().splitlines():
        m = RE_NB_INNER.search(line)
        if m:
            return fortran_float(m.group(1))
    return None


def write_crust_table(path: Path, rows: list[dict], model: str,
                      label: str, fs_model: str, fit: str,
                      drip: dict | None, cc: dict) -> None:
    """Write the crust table requested for the LL study, up to the crust-core."""
    with path.open("w") as fh:
        fh.write(f"# {label}\n")
        fh.write(f"# force = {model}, FS model = {fs_model}, fit = {fit}\n")
        fh.write("#\n")
        fh.write("# Outer-Inner Crust Transition (neutron drip):\n")
        if drip is None:
            fh.write("# not reached on this density mesh\n")
        else:
            fh.write(f"# nB_drip = {drip['nB']:.6e} fm-3,"
                     f"  E/A-m_n = {drip['e2a']:.6e} MeV,"
                     f"  P = {drip['P']:.6e} MeV/fm3\n")
        fh.write("#\n")
        fh.write("# Crust-Core Transition:\n")
        fh.write(f"# nB_cc = {cc['nB']:.6e} fm-3,"
                 f"  E/A-m_n = {cc['e2a']:.6e} MeV,"
                 f"  P = {cc['P']:.6e} MeV/fm3\n")
        fh.write("#\n")
        fh.write(OUT_HEADER + "\n")
        for r in rows:
            fh.write("".join(f"{r[c]:14.6e}" for c in
                             ("nB", "Acl", "Zcl", "ncl", "Ye", "ng",
                              "VWS", "e2a", "P", "cs2")) + "\n")


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    cfg = json.loads(MODELS_JSON.read_text())
    known = [k for k in cfg["models"] if not k.startswith("_")]

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("models", nargs="*", default=None,
                    help=f"models to run (default: LL*). known: {', '.join(known)}")
    ap.add_argument("--fs-model", default="FS4", choices=["FS1", "FS2", "FS3", "FS4"],
                    help="finite-size model (default: FS4)")
    ap.add_argument("--fit", default="Ett", choices=sorted(FIT_TAG),
                    help="which CLDM fit to read back (default: Ett)")
    ap.add_argument("--solve", default="y", choices=["y", "n"],
                    help="solve Pcl = 0 (default: y)")
    ap.add_argument("--lorene", default="n", choices=["y", "n"])
    ap.add_argument("--omni", default="n", choices=["y", "n"])
    ap.add_argument("--compose", default="y", choices=["y", "n"])
    ap.add_argument("--tov", default="y", choices=["y", "n"])
    ap.add_argument("--tag", default=None,
                    help="suffix for the result files (default: <FS>-<fit>)")
    ap.add_argument("--keep-inputs", action="store_true",
                    help="leave matterBarT0MM.in / neutronStar.in set to the "
                         "last model instead of restoring them")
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
    fit_tag = FIT_TAG[args.fit]
    flags = {"dofixedZ": 0, "doCrust": 1}
    init = {"Acl": 60.0, "ncl": 0.167, "Ye": 0.4, "ng": 0.0}
    out = {"LORENE": args.lorene, "OMNI": args.omni,
           "COMPOSE": args.compose, "TOV": args.tov}

    logdir = RESULTS / "logs"
    if not args.dry_run:
        logdir.mkdir(parents=True, exist_ok=True)

    backups = {p: p.with_suffix(p.suffix + ".bak") for p in (MM_IN, NS_IN)}
    for src, dst in backups.items():
        shutil.copy2(src, dst)

    rows: list[dict] = []
    try:
        for name in models:
            model = cfg["models"][name]
            line = write_mm_input(cfg["mm_type"], model)
            write_ns_input(name, args.fs_model, args.fit, args.solve,
                           flags, init, out)
            fs_file = fs_param_path(name, args.fs_model, args.fit)
            be_file = BE_DIR / f"nucBE-{name}.in"

            print(f"\n=== {name} : {model.get('label', '')}")
            print(f"    matterBarT0MM.in : {line}")
            print(f"    neutronStar.in   : model={args.fs_model} fit={args.fit} "
                  f"solve={args.solve} force={name}")

            if not fs_file.is_file():
                print(f"    SKIPPED: no fitted CLDM parameters "
                      f"({fs_file.relative_to(CODE)}).  Run run_cldm_fit.py first.")
                rows.append({"model": name, "status": "no-fs-params"})
                continue
            print(f"    FS parameters    : {fs_file.relative_to(CODE)}")

            if args.dry_run:
                print(f"    nucBE            : {be_file.relative_to(CODE)}"
                      f"{'' if be_file.is_file() else '  (absent -> would be seeded)'}")
                continue

            note = seed_nucbe_file(be_file, name, tag)
            print(f"    nucBE            : {be_file.relative_to(CODE)}"
                  f"{'  ' + note if note else ''}")

            log = logdir / f"{name}-{tag}.log.gz"
            GGEOS.unlink(missing_ok=True)   # so a crashed run cannot look fine
            for stale in CRUST_OUT.glob(f"MMNR-Crust-{name}*"):
                stale.unlink()
            res = run_ns(log)
            crust22 = None
            if res["returncode"] == 0 and GGEOS.is_file():
                matches = sorted(CRUST_OUT.glob(f"MMNR-Crust-{name}*"))
                crust22 = matches[-1] if matches else None
            if res["returncode"] != 0 or not GGEOS.is_file() or crust22 is None:
                print(f"    FAILED (rc={res['returncode']}), see {log}")
                rows.append({"model": name, "status": "failed",
                             "log": str(log.relative_to(PROJ))})
                continue

            table = read_crust_table(crust22, GGEOS)
            if not table:
                print(f"    FAILED: {crust22} holds no crust table, see {log}")
                rows.append({"model": name, "status": "empty-crust",
                             "log": str(log.relative_to(PROJ))})
                continue

            # The Fortran writes this table only up to i_cc, so the last row is
            # the crust-core transition.  Neutron drip is the first row with a
            # non-zero neutron gas.
            cc = table[-1]
            nb_drip = read_nb_drip(crust22)
            if nb_drip is not None:
                drip = min(table, key=lambda r: abs(r["nB"] - nb_drip))
            else:
                drip = next((r for r in table if r["ng"] > 0.0), None)

            RESULTS.mkdir(parents=True, exist_ok=True)
            dat = RESULTS / f"crust-{name}-{args.fs_model}-{fit_tag}.dat"
            write_crust_table(dat, table, name, model.get("label", ""),
                              args.fs_model, args.fit, drip, cc)

            drip_txt = (f"nB_drip = {drip['nB']:.4e} fm-3" if drip
                        else "no neutron drip on this mesh")
            print(f"    {len(table)} points, {drip_txt}, "
                  f"nB_cc = {cc['nB']:.4e} fm-3  ({res['walltime']:.0f} s)")
            print(f"    saved -> {dat.relative_to(PROJ)}")

            row = {
                "model": name, "label": model.get("label", ""),
                "fs_model": args.fs_model, "fit": args.fit,
                "status": "ok", "nPoints": len(table),
                "nB_drip": drip["nB"] if drip else None,
                "e2a_drip_MeV": drip["e2a"] if drip else None,
                "P_drip_MeV_fm3": drip["P"] if drip else None,
                "Acl_drip": drip["Acl"] if drip else None,
                "Zcl_drip": drip["Zcl"] if drip else None,
                "nB_cc": cc["nB"],
                "e2a_cc_MeV": cc["e2a"],
                "P_cc_MeV_fm3": cc["P"],
                "Acl_cc": cc["Acl"], "Zcl_cc": cc["Zcl"], "Ye_cc": cc["Ye"],
                "walltime_s": round(res["walltime"], 1),
            }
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

    ok = [r for r in rows if r.get("status") == "ok"]
    if not ok or args.dry_run:
        return 0 if args.dry_run else 1

    RESULTS.mkdir(parents=True, exist_ok=True)
    csv_path = RESULTS / f"summary-{tag}.csv"
    json_path = RESULTS / f"summary-{tag}.json"
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with csv_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    json_path.write_text(json.dumps(rows, indent=2) + "\n")

    print(f"\n{args.fs_model} / {args.fit} crust transitions")
    head = ["model", "nB_drip", "P_drip", "nB_cc", "e2a_cc", "P_cc", "Ye_cc"]
    print("  " + "".join(f"{h:>14}" for h in head))
    for r in ok:
        cells = [r["model"],
                 f"{r['nB_drip']:.4e}" if r["nB_drip"] is not None else "-",
                 f"{r['P_drip_MeV_fm3']:.4e}" if r["nB_drip"] is not None else "-",
                 f"{r['nB_cc']:.4e}", f"{r['e2a_cc_MeV']:.4f}",
                 f"{r['P_cc_MeV_fm3']:.4e}", f"{r['Ye_cc']:.4f}"]
        print("  " + "".join(f"{c:>14}" for c in cells))
    print(f"\nwritten: {csv_path.relative_to(PROJ)}, {json_path.relative_to(PROJ)}")
    return 0 if len(ok) == len(rows) else 1


if __name__ == "__main__":
    sys.exit(main())
