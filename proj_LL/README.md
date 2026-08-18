# proj_LL — LL1–LL4 meta-model + CLDM crust

Four new meta-model (MM) parameter sets, all sharing
`Esat = -16.2 MeV`, `nsat = 0.156 fm^-3`, `Ksat = 256 MeV`, `Esym = 31.7 MeV`,
bare nucleon mass (`m*/m = 1`), and differing only in the isovector slope /
curvature:

| model | Lsym (MeV) | Ksym (MeV) |
|-------|-----------:|-----------:|
| LL1   | 44         | -58        |
| LL2   | 60         | -41        |
| LL3   | 76         | -12        |
| LL4   | 92         | +33        |

`code_MM/` is the Fortran library of the meta-model + CLDM crust
(Grams, Somasundaram, Margueron, Reddy, Phys. Rev. C **105**, 035806 (2022)).
**The Fortran sources are not modified by this project**; everything is driven
from `scripts/`.

## CLDM finite-size fit

```bash
python3 scripts/run_cldm_fit.py            # fit LL1..LL4, FS4, loss function dE
```

`scripts/run_cldm_fit.py` loops over the NEP sets defined in
`scripts/models_LL.json` and, for each of them,

1. encodes the NEP into the integer format of `code_MM/inputs/matterBarT0MM.in`
   (multipliers taken from `matterBarT0All_convert_MM`) and writes them on the
   first line of that file,
2. sets `force = "<model>"` together with the FS model / loss function in
   `code_MM/inputs/nucleusCLDM.in`,
3. seeds `code_MM/inputs/FSparameters/paramFitEtot-<model>-FS4.in` with scaling
   factors equal to 1 when the file is missing or empty — a model that has not
   been fitted yet has no such file, and `nucleusCLDM_read_inputs` reads it
   unconditionally.  The values are irrelevant for the fit itself, since
   `nucleusCLDMFit_read_inputs` resets all factors to 1 before the
   Gauss-Newton iterations,
4. runs `./bin/nucleusCLDMFitMain.e`, parses the optimized factors and the
   residuals, and stores the result back into the `FSparameters` file so the
   crust / neutron-star codes can use the model,
5. restores `matterBarT0MM.in` and `nucleusCLDM.in` afterwards (use
   `--keep-inputs` to leave them set to the last model).

Useful options: `--fs-model FS1..FS4`, `--fit Ett|E2A|std`, `--dry-run`,
`--no-save`, `--tag`, and a positional list of models.

Outputs land in `results/cldm_fit/`: `summary-<tag>.csv`, `summary-<tag>.json`
and the full (gzipped) Fortran output in `logs/<model>-<tag>.log.gz`.

### Results — FS4, minimization of `dE` (AME2016, 3370 nuclei)

| model | CCoul | Csurf,sat | Csurf,sym | Ccurv,sat | Cβ | ΔE (MeV) | ΔE/A (MeV) |
|-------|------:|----------:|----------:|----------:|----:|---------:|-----------:|
| LL1 | 0.98595 | 1.10661 | 1.16920 | 0.90854 | 0.71487 | 2.7459 | 0.04244 |
| LL2 | 0.98777 | 1.10434 | 1.15072 | 0.79972 | 0.71577 | 2.7580 | 0.04004 |
| LL3 | 0.98949 | 1.10208 | 1.11969 | 0.67312 | 0.71652 | 2.7900 | 0.03807 |
| LL4 | 0.99109 | 1.09991 | 1.07712 | 0.53004 | 0.71643 | 2.8535 | 0.03729 |

Validation of the pipeline: `python3 scripts/run_cldm_fit.py SLy4 --no-save`
gives `0.96836 1.03254 1.25627 1.10022 0.97863`, ΔE = 2.7233 MeV,
ΔE/A = 0.04601 MeV, to be compared with the SLy4_MM/FS4/ΔE row of the paper's
supplemental material (`0.9684 1.0322 1.2543 1.1340 0.9812`, ΔE = 2.72 MeV,
ΔE/A = 0.046 MeV).
