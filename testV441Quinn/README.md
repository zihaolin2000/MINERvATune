# Quinn's v4.4.1 central-value weights on MAD Truth

## PRL Errata rates, cross sections, and comparison plot

From the project root with GENIEstudy and the 2026 MAT environment loaded:

```bash
bash testV441Quinn/runone.sh
```

The script reads all entries in `workdir/shortMC.txt`, uses the Dan CH Truth
selection, and fills both PRL Errata 3D grids. It writes
`rates_quinn_v441_ccnumu_flux/`, `xsec_quinn_v441_ccnumu_flux/`, and
`prl_quinn_v441_ccnumu_flux.pdf` under `workdir/testV441Quinn/`. The PDF draws
both Quinn-weighted and unit-weight GENIE v2 predictions from the same
selected events against the Errata data, including pre-FSI `pn` and
`pp` curves. Cross-section conversion uses the existing provisional CH
normalization.

Add `--match-flux` to use the flux settings of our v4.4.1 comparison.
That run uses the separate `quinn_v441_matched_flux` output names. For a
bounded check, pass `--input /path/to/master.root --max-entries 2000`.

## Inspect individual event weights

The runner executes the supplied `GetStandardWeightV4p4p1` function from
`workdir/getweight_v441_Quinn.py` and reads its support methods and flags from
`workdir/SystematicsUniverse_Quinn.py`. It loads Quinn's
`PythonMinervaUniverse.h` with this project's MINERvA101_2026 MAT
libraries and calibrations. The test selects the v4.4.1 function explicitly
because the full copied module selects v4.3.1 by default.

Keep the two supplied Python files in the ignored `workdir/` directory. They are
listed in `.gitignore` and need to be supplied separately if this workflow
is used from a fresh checkout.

From the project root with GENIEstudy and the 2026 MAT environment loaded:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
input=$(sed -n '4p' workdir/shortMC.txt)
python -B testV441Quinn/run_quinn_cv.py --input "$input" \
  --entry 320943 --entry 426310 --entry 540834 \
  --output workdir/testV441Quinn/quinn_ccnumu_flux_check.csv
```

The default reads Quinn's CCNuMu flux settings. Add `--match-flux` and
choose a new output filename to use the flux configuration of our
v4.4.1 comparison. Both runs apply Quinn's FSI rule to GENIE interaction
types 1, 2, and 8. The output records the individual factors and the
total returned by her function.
