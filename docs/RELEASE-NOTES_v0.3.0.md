# disegreg v0.3.0 -- release notes (3 Dec 2026)

Shared analysis package for the paper *"Dislocation Defect Phases and how to find them"*.

**Definition set: D3, rev. 1** (2 Dec 2026) = **D2 rev. 3 unchanged** + sections 18-25 of
[docs/DEFINITIONS.md](https://github.com/biterik/DISLOC-SEGREGATION-ANALYSIS/blob/v0.3.0/docs/DEFINITIONS.md):
the strain built into the single-dislocation cells. Every D1 and D2 quantity is defined and computed identically in D3: on
20 real runs (Ni-Nb Mendelev 2022, Ni-Cu Lee-Shim MEAM, Ni-Au Zhou 2004) every Stage-2, Stage-3 and Gamma(R) value of D2
is identical under D3 (240 320 cells); only the ROLE of the rows against the in-cell far field c_B changes (section 19).
D3 is the default; `--definitions D2` / `D1` give the v0.2 / v0.1 outputs. Numbers quoted with this version carry the label D3.

## Why
The single-dislocation cells are periodic along the glide direction with the average period of the two half crystals, so
the half that lacks one slab of the edge component b_e is stretched by ~ +b_e/(2 L) and the other compressed (edge cell
+-0.50 %). A solute larger than the host goes to the tensile half (Zhou Au edge: c_up / c_low = 2.4). Within ~20-30 A of
the line the stress is that of an isolated dislocation; the artefact is the far field, which is therefore no longer one
clean reference composition. Separately, a cell held at a lattice parameter other than the stress-free one carries a
uniform offset (large only for the old Zhou runs).

## What is new
- **Per-half far field** (section 18): B- below and B+ above the glide plane, without a 20 A band around it; half ratio,
  ln ratio, logit difference; symmetric far field c_B* with logit(c_B*) = [logit(c_B-) + logit(c_B+)] / 2 (= the geometric
  mean in the dilute limit).
- **Reference roles** (section 19): headline / check numbers only against the primary reference -- x_bc of an accepted
  stress-free bulk control; without one x_iso, flagged "short-isotherm reference" (short isotherms are 2.5-4 % low near
  coexistence). c_B is never a reference (role "diagnostic"); c_B* / x_ref = uniform cell-offset check.
- **Same-box control** (section 20, `cell_type: bulk_control_samebox`): no dislocation, fixed volume at the runs' lattice
  parameter and z faces; reference `x_sb` with role "reference_check" (cancels a uniform offset to first order).
- **Effective offset** Delta_eff = Delta + ln(c_B* / x_bc), dilute-limit formula, flagged above x = 0.05 (section 21).
- **Gamma vs the local half** (section 22): for R >= 40 A each atom against its own half's far field (ref `c_B_half`).
- **Supersaturation flag** (section 23): the richer half vs x_coex at 2 sigma -> column `far_field_vs_coex`.
- **Per-half order monitor** (section 24): solute neighbours per solute, largest cluster and L1_2-like nuclei in B-, B+
  and the 20-40 A bands -- the core of the former proposal P5 (the rest of P5 stays a proposal).
- **Tensile half** (section 25) from the atoms per (111) layer of each half (no sign convention); optional manifest field
  `tensile_half` checked.
- Manifest fields (schema stays 1): `bulk_control_samebox`, `x_coex`, `x_coex_error`, `x_coex_source`, `tensile_half`.
  Results table: columns `ref_flag`, `far_field_vs_coex`, `tensile_half`.

## What is tested how
| feature | exact synthetic tests | on real project data |
|---|---|---|
| D3 = D2 for every D2 quantity | yes (bit-identical records) | yes: 20 runs, 240 320 cells identical (M5 and cmmg) |
| per-half far field, c_B*, band | yes (logit identity, band edges, brute-force counts) | yes: Mendelev Nb up/low 1.00 / 1.10-1.12 / 1.18-1.21 / 1.20-1.26 (d0-d90), Zhou Au 1.01 / 1.57 / 2.15 / 2.41, Lee-Shim Cu 1.25-1.37 -- as measured by the projects (regression/results/d3/) |
| tensile half from layer counts | yes | yes: upper half in all 16 non-screw cells, relative difference = b_e / L to 3-4 digits |
| Gamma vs local half, Delta_eff, supersaturation flag, reference roles, same-box acceptance | yes, incl. the command line end to end | **synthetic only** -- no stress-free / same-box control and no x_coex in the regression manifests yet |
| L1_2-like nuclei | yes (an L1_2 block found, none in a random 2 % alloy) | negative control only (0 nuclei in Ni-Nb, Ni-Cu, Ni-Au) |

175 tests pass on macOS arm64 (M5). Known limit (regression/results/d3/README.md): for the strongly partitioning Zhou Au
the logit mean cancels the half strain only to first order; c_B* still falls by 8 % from the screw to the edge cell
(0.0220 -> 0.0203), 4-5 x less than the uniform offset of those cells (c_B* / x_bc = 1.34-1.45).

## Unchanged
OVITO 3.17.2 exactly; v0.1/v0.2 manifests, Stage-1 cache entries (same cache key) and every D1 and D2 number.

Full list of changes: [CHANGELOG.md](https://github.com/biterik/DISLOC-SEGREGATION-ANALYSIS/blob/v0.3.0/CHANGELOG.md).

Funded by the Deutsche Forschungsgemeinschaft (DFG) through Project A02 of the SFB 1394, Project ID 409476157.
