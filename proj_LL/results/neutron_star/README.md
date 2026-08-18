# Neutron-star / crust runs for the LL series

Produced by `scripts/run_neutron_star.py` (see its docstring for usage).

```bash
python3 scripts/run_neutron_star.py
```

## Files

| file | content |
|---|---|
| `crust-<model>-FS4-Etot.dat` | crust table, surface up to and including the crust-core transition |
| `summary-FS4-Ett.csv` / `.json` | both transitions + the NEP of every model |
| `logs/<model>-FS4-Ett.log.gz` | full stdout of `bin/neutronStarMain.e` |

Columns of `crust-*.dat`:

```
nB(fm-3)  Acl  Zcl  ncl(fm-3)  Ye  ng(fm-3)  V_WS(fm^3)  E/A-m_n(MeV)  P(MeV/fm^3)  vs/c**2
```

`E/A-m_n` is the energy per baryon relative to the neutron rest mass (the `e_beta` of
EPJA 58:56 Fig. 5) and `vs/c**2` is dimensionless.

## Inputs each run sets

* `inputs/matterBarT0MM.in` line 1 — NEP of the model, integer-encoded
* `inputs/neutronStar.in` — `force = "<model>"`, `model = "FS4"`, `fit = "Ett"`, `solve = "y"`
* `inputs/FSparameters/paramFitEtot-<model>-FS4.in` — CLDM scaling factors from `run_cldm_fit.py`
* `inputs/LowestBindingEnergy/nucBE-<model>.in` — created if absent, see below

Both files the driver rewrites are restored afterwards (`--keep-inputs` to keep them).

## Four traps in the Fortran output, worked around in Python

None of these required touching the Fortran, but they are worth knowing.

**1. The crust table does not go where the `open` says.**
`neutronStarIo.f95:545` opens unit 30 on `res-v0.20/neutronStar-nucData/eos_GMSR_<force>.out`.
`neutronStar_compute_nseos`, called afterwards, re-opens unit 30 on `GGeos.dat`
(`neutronStarCore.f95:173`). The first file is therefore closed empty, and every later
`write(30,...)` — the two transition headers and the crust table of
`neutronStarIo.f95:655-693` — lands in `code_MM/GGeos.dat`, appended after the 4-column
debug dump written there by `compute_nseos` itself. `GGeos.dat` carries no model tag and
is overwritten by every run, so the driver copies it out (renamed and stripped of the
debug dump) right after each run finishes. Today it is used only for `vs²/c²`
(`eos(4,:)`) — see trap 2 for why `rho` and `press` are *not* read from it.

*Two-line fix, if you ever want it:* give the crust table its own unit (30 → 31) in
`neutronStarIo.f95` at lines 545, 655-663, 693 and 700.

**2. `rho` and `press` on unit 30 are unreliable — read `crust(7,:)` / `eos2(3,:)` from unit 22 instead.**
This is more than a units problem. `uMEosBeta%eos(2,:)`/`eos(3,:)` (unit 30's `rho`/`press`,
filled in g/cm³/dyn/cm² by `neutronStarCore.f95:319-321` — the fields meant for
TOV/Lorene output) carry a **real discontinuity**: sampling any LL or SLy5 run shows `rho`
jumping ~10% and `P` ~10-20% between adjacent density points at several places in the inner
crust, even though the CLDM solution itself (`Acl, Zcl, ncl, Ye, ng, V_WS`) is perfectly
smooth across the same points. Reconstructing `E/A - m_n` from that `rho` (`rho/nB - m_n`)
amplifies this into a spike of *hundreds of MeV* right after neutron drip — an early version
of `run_neutron_star.py` did exactly this and produced exactly that spike.

`crust(7,:) = crustBeta%e2a_tot`, written to **unit 22**
(`res-v0.20/neutronStar-nucData/MMNR-Crust-<force>...`, see trap 3 for the filename) at
`neutronStarIo.f95:690`, is the same energy computed a different way and has **zero**
outliers across all five models checked (LL1-4, SLy5) — this is the quantity actually
plotted as `e_beta` in EPJA 58:56 Fig. 5. `eos2(3,:) = crustBeta%p_tot`, also on unit 22,
is the *same* pressure value as unit 30's (both are literally `crustBeta%p_tot` read at the
same loop index, just before/after the g/cm³→dyn/cm² conversion), so the pressure jumps
described above are visible on unit 22 too and are **not** a unit-30-specific artifact —
they reflect real low-precision convergence of the CLDM's `P_cl = 0` constraint at points
where the absolute pressure is tiny (worst just above neutron drip, and worst of the five
models for LL4, which even has a few negative-pressure points right before its crust-core
transition). `run_neutron_star.py` now sources `Acl, Zcl, ncl, Ye, ng, V_WS, E/A-m_n, P`
from unit 22 and only `vs²/c²` from `GGeos.dat` (matched by row index, with an `nB`
consistency check), and plots that mask out non-positive values on the log-scale panels of
`plot_crust.py` rather than let them read as a plunge to `-inf`.

The transition header lines printed on both units are mislabelled the same way as the old
`rho`/`press` columns: their `rho` is `e/A - m_n + BE` in MeV **per baryon** (`eos2(2,:)`),
and their `mu_cl_n` is `nB` again (`eos2(1,:)`). Only `nB_inner` / `nB_cc` are read from
there; every other transition quantity in `crust-*.dat`'s header is read off the row of the
table nearest that `nB`.

**3. The output file names are truncated.**
`neutronStar_write_nsEOS` declares `force` as `len=common_length_max` (200) while the
dummy `ns_force` of `neutronStar_read_inputs` is `len=common_length_6` (6). Only the
first 6 characters are ever set, so `trim(force)` keeps the trailing blanks and the
uninitialised tail — whose first NUL truncates the file name at the OS level. That is why
the files are called `MMNR-Crust-LL1   ` rather than
`MMNR-Crust-LL1-FS4-Fit-Etot.dat`, and it also affects the pre-existing `H3`, `SLy5` and
`BSK16` files. Declaring `force` as `character(len=common_length_6)` fixes it. The driver
locates the file with `glob("MMNR-Crust-<model>*")` and deletes stale matches before each
run so a leftover from a previous model can't be picked up by mistake.

## `nucBE-<model>.in`

`neutronStar_read_inputs` opens `inputs/LowestBindingEnergy/nucBE-<force>.in`
unconditionally. It holds `BE (MeV), A, Z` of the most bound nucleus and is used only as
the mass offset `massRef = m_n c² - BE`.

For a model that has none, the driver derives it from the CLDM fit log: the most bound
nucleus of the converged Gauss-Newton iteration. This is the prescription of
Grams, Margueron, Somasundaram & Reddy, EPJA 58:56 (2022), Table 3 — `min(e_nuc)` and
`(A,Z)_min`, "the reference mass shall be fixed to be the minimum energy per particle
predicted by the considered model" (Sect. 4). It reproduces the existing hand-made files:
SLy5 → −8.67 at (68,30), BSK14 → −8.72 at (68,30), H2 → −8.37 at (70,30).

Values obtained for the LL models (FS4/Ett):

| model | BE/A (MeV) | A | Z |
|---|---|---|---|
| LL1 | 8.7668 | 65 | 29 |
| LL2 | 8.7718 | 65 | 29 |
| LL3 | 8.7771 | 65 | 29 |
| LL4 | 8.7824 | 65 | 29 |

The chart-wide minimum sits at (65,29) rather than the (68,30) of the paper, but the two
are degenerate to ~1 keV/nucleon (for the SLy4 validation log: 8.7594 at (65,29) against
8.7582 at (68,30)), so the resulting offset is unaffected at the precision that matters.

## Results

| model | Lsym | Ksym | n_drip (fm⁻³) | n_cc (fm⁻³) | E/A-m_n at cc (MeV) | P_cc (MeV/fm³) | Ye_cc |
|---|---|---|---|---|---|---|---|
| LL1 | 44 | −58 | 2.495e-4 | 7.771e-2 | 9.807 | 0.1271 | 0.0411 |
| LL2 | 60 | −41 | 2.630e-4 | 6.371e-2 | 7.152 | 0.1474 | 0.0290 |
| LL3 | 76 | −12 | 2.847e-4 | 5.521e-2 | 4.368 | 0.1554 | 0.0182 |
| LL4 | 92 | +33 | 3.563e-4 | 3.291e-2 | 1.014 | 0.0397 | 0.0068 |
| SLy5 (validation) | 48.28 | −112.4 | 2.462e-4 | 7.591e-2 | 8.411 | 0.3173 | 0.0336 |

`n_cc` falls monotonically as `Lsym` rises, the expected anti-correlation. `n_drip` stays
inside the 2.4–3.2 × 10⁻⁴ fm⁻³ spread of EPJA 58:56 Table 4 except for LL4, whose
`Lsym = 92` MeV is well above the stiffest model in that paper (`DHS_L69`, 69 MeV). SLy5's
own transitions (2.462e-4, 7.591e-2) closely match the paper's own SLy5 row (2.44e-4,
7.63e-2), confirming the pipeline end-to-end. `P_cc` is not monotonic in `Lsym` — LL4
transitions early enough that its pressure at the transition drops below the others.

`plots/crust_LL_SLy5-*.png` (via `scripts/plot_crust.py`) compares LL1-4 against SLy5 in
the style of EPJA 58:56 Figs. 5 and 8.

## Note on the binary

`code_MM/sources/neutronStar/neutronStarIo.f95` has an uncommitted edit (the
`SLY5_MM(GMSR)` reference header commented out at line 633) that is **not** in the
compiled `bin/neutronStarMain.e`. It only affects a comment line written to unit 22 ahead
of the transition headers, not any of the columns this driver reads, so the results above
are unaffected. Rebuild with `make` to bring the binary in sync.
