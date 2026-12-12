# disegreg v0.4.0 -- release notes (12 Dec 2026)

Shared analysis package for the paper *"Dislocation Defect Phases and how to find them"*.

**Definition set: D4, rev. 1** (12 Dec 2026) = **D3 rev. 1 unchanged** + section 26 of
[docs/DEFINITIONS.md](https://github.com/biterik/DISLOC-SEGREGATION-ANALYSIS/blob/v0.4.0/docs/DEFINITIONS.md):
runs WITHOUT a coexistence line. For every run WITH a coexistence line every quantity is defined and computed identically
in D4: on 73 real runs + 7 bulk controls (Nb-Au, Ni-Cu, TURLO demo runs; Ni-Nb Mendelev runs with their real
stress-free and same-box controls) every value of every Stage-2, Stage-3, Gamma(R), results and Stage-4 table of v0.3.0 /
D3 is identical under v0.4.0 / D4 (5 776 514 cells, 0 differences); not even a role changes.
D4 is the default; `--definitions D3` / `D2` / `D1` give the earlier outputs (and refuse a manifest without a line).
Numbers quoted with this version carry the label D4.

## Why
The second-temperature campaign runs every Ni-X potential at T = 0.5 T_m. There, three Ni-Cu potentials
(Fischer2018-EAM 850 K, Onat2013-EAM 780 K, LeeShim2004-MEAM 1000 K) have no first-order miscibility gap: T is at or above
the critical point, so Ni and Cu mix in any proportion. There is no coexistence line, hence no dmu_coex and no offset
Delta = (dmu - dmu_coex)/kT, which v0.3.0 required in every manifest. These runs are defined by their bulk solute fraction
(the same bulk Cu fraction as the 300 K rows). The same holds for any potential above its critical temperature and any
alloy with complete solubility.

## What is new
- **Manifest** (26.1): `coex_line: none`; `dmu_coex`, `delta`, `x_coex`, `x_coex_error`, `x_coex_source` absent (or
  null); `dmu_coex_source` gives the reason. Schema 1 unchanged: every existing manifest stays valid.
- **Reference** (26.2): such a run must name a bulk control (`x_ref_source: bulk_control`; the short isotherm is refused --
  there is no line to judge its bias against, and near the critical point x reacts very strongly to dmu). Only an accepted
  x_bc is primary; without one the run has no headline number and `ref_flag` says why. Runs and controls must agree on
  having a line or not.
- **Not applicable** (26.3): Delta, Delta_eff and the far-field supersaturation flag (`far_field_vs_coex` = "not
  applicable (no coexistence line)"). Everything else as in D3, incl. `cell_offset_check` = c_B* / x_bc (the line-free
  part of Delta_eff).
- **Stage 4** (26.5): sets without a line are ordered and grouped by dmu / kT; new columns `dmu`, `dmu_2` in every row.
  The uptake exponent n_up = Delta ln c_C / Delta ln x_ref never used Delta, so it is computed as before.
- **Results table**: new columns `dmu`, `coex_line`.
- **`disegreg plot xref`**: any results quantity vs the run's reference composition (default x_bc, log axis), one series per
  character, potential and temperature -- the common abscissa for 300 K and 0.5 T_m rows matched by bulk composition.

## Compatibility
- Outputs of a run with a coexistence line: identical to v0.3.0 / D3 except the label, the tool version, and the added
  columns (`dmu`, `coex_line` in the results table; `dmu`, `dmu_2` in the Stage-4 table).
- `disegreg plot delta` / `plot uptake` leave out runs without a Delta, with a note.

## Checks
- 187 tests on the M5 (12 new in tests/test_no_coex_line.py: manifest rules, Stage-3 pieces, an end-to-end run with
  bulk controls with and without a line, results table, Stage 4, plots).
- Regression on real runs (M5): regression/results/d4/README.md -- 0 differences in 5 776 514 cells.

## Cite
Concept DOI (all versions) 10.5281/zenodo.24513776; the DOI of v0.4.0 is in README.md and CITATION.cff.
