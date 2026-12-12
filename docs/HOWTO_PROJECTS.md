# How a project instance calls disegreg

For the Claude instances that own the simulation projects (Ni-Cu, Nb-Au, Ni-Al, TURLO-REDO). disegreg is used
read-only: never edit its code or definitions from a project; report problems to the analysis-tool instance.

## 1. Write one manifest per run (Stage 0)

```bash
disegreg manifest template > <run folder>/<run_id>.disegreg.yaml     # every field, with its meaning
disegreg manifest check <run folder>/<run_id>.disegreg.yaml           # must print OK
```
The manifest lives in the project folder (owned by the project). Rules that matter most:
- `dmu` in the convention mu_solute - mu_host; `dmu_lammps` / `dmu_lammps_sign` state how the LAMMPS input writes it.
- `frame`, `a_cell` and `z_gp` come from the cell-builder metadata, never typed from memory; say where in `*_source`.
- `x_ref_source`: `bulk_control` (with the run id) or `isotherm` (with `x_iso`); without a bulk control give the reason.
- Paths may be relative to the manifest file, so the same manifest works on the M5 and on cmmg if it sits in the run folder.
Demo manifests: `examples/manifests/` (Ni-Cu d60 Lee-Shim, Nb-Au d60 Mendelev, TURLO t50 R3).

## 2. Run the analysis

On the M5 (environment `disegreg`, see README):
```bash
conda run -n disegreg disegreg analyse <manifest(s)> --out <project analysis folder>
```
On cmmg (docs/CMMG.md): Stage 1 for many dumps as a job array (`disegreg slurm ...`, Erik submits), then
`/cmmc/ptmp/$USER/conda-envs/disegreg/bin/disegreg analyse <manifests> --out <folder>` (cheap: ~1 s per snapshot).

Output per run: `<run_id>_stage2_D1.csv` (one row per snapshot x quantity), `<run_id>_stage3_D1.csv` (window means with
block-averaging errors and drift tests), `<run_id>_gammaR_D1.csv` (the Gamma(R) curve, R = 5-60 A, for the supplement),
each with a `.provenance.json` (tool version, definition set, SHA-256 of the dumps, the manifest). Across runs:
`disegreg table <folders> --out results_D1.csv`.

**Copy (rsync) the MC stream together with the dumps**, always in the same rsync call. Stage 3 takes the averaging window from
the stream; snapshots later than the end of the stream are not used. Since v0.1.1 `disegreg analyse` prints a WARNING with
their number (`snapshots_after_window_signal` in the Stage-3 provenance); v0.1.0 dropped them silently.

Columns to know: `basis` = distance used (`r` the one actually used, `r_dxa` DXA only); `ref` = reference composition of
E, Gamma and alpha_xref (`c_B` the snapshot's own far field, `x_iso` the isotherm from the manifest, `x_bc` a bulk-control
value given with `--x-ref`). Without a bulk control every such number exists for both `c_B` and `x_iso` (DEFINITIONS 5).
`role` (results table): `headline` = Gamma(20 A) under r, `check` = Gamma(40 A), `curve` = other R.

## 3. Read the flags before quoting a number

- `mode` (Stage 2): `polyline` = DXA found the whole line; `mixed` = the fallback axis was used in some slabs; compare
  Gamma under `r` and `r_dxa` to see the size of the switch.
- `z_gp_flag`: manifest glide plane and the lines disagree by more than one (111) spacing -- check the manifest (or the
  dislocation moved out of its glide plane).
- Stage 3 `converged` and `signal_plateau`: without a block-averaging plateau the error bar is a lower bound. Drift
  criterion `change_se` (|change| < 2 SE(change)); the old rule's verdict is in `flat_rev3_sem`, for comparison only.
- `check_required`: the fallback axis was active in the window -> quote Gamma(40 A) (`role` check) next to Gamma(20 A).
- `paper_flag` = "no paper number before bulk control" (ACE Ni-Cu without a bulk control): do not put that run's
  enrichments or Gamma into the paper.
- Quote numbers with the definition set (D4 since v0.4.0; D3 numbers are unchanged in D4) and the tool version from the
  provenance file. Under D3 / D4 quote only
  rows with role `headline` / `check` (they exist only for the primary reference, see the v0.3 additions below).

## Project notes

| project | solute column of the MC stream | dmu sign in LAMMPS | remarks |
|---|---|---|---|
| Cu-AT-DISLOCS-Ni-EAM-MEAM-ACE (Ni-Cu) | `nCu_interior` | +1 (fix atom/swap) | builder metadata: 00_CORRECTED-CELLS-A0-3.52 gate reports (glide gap at a = 3.52 A: scale by a_cell / 3.52) |
| Nb-Au-AT-DISLOCS-Ni-ACE-EAM | `nSol_interior` | +1 (DMU = mu_Nb - mu_Ni) | EAM-X Au counts are tiny (x ~ 1e-5): x_ref from the isotherm (dilute law), not from a bulk control |
| TURLO-REDO (Cu-Zr) | `NZr_mcgroup` | -1 (fix sgcmc: DMU_SGC = -dmu) | free (111) z faces; complexion runs are `mixed`; PTM label 4 = icosahedral |

## v0.4 additions (definition set D4 -- runs without a coexistence line; docs/DEFINITIONS.md section 26)
- Output files become `<run_id>_stage2_D4.csv` etc.; for a run WITH a coexistence line every number is the D3 number.
- A run at a temperature where the potential has NO first-order miscibility gap (at or above the critical point, e.g. the
  Ni-Cu 0.5 T_m rows of SEG-HALF-TM) has no dmu_coex and no Delta. Its manifest (and its bulk control's manifest) says
  ```yaml
  coex_line: none
  dmu_coex_source: "no first-order gap at 850 K (POTENTIAL-AUDIT thread 13, HALF-TM-RUN-TABLE_2026-12-12.dat)"
  ```
  and leaves out `dmu_coex`, `delta`, `x_coex`, `x_coex_error`, `x_coex_source` (giving one of them is an error).
  `dmu_coex_source` must give the reason. Such a run MUST name a bulk control with `x_ref_source: bulk_control`
  (isotherm refused), and the bulk control must have `coex_line: none` too.
- In the outputs: `delta` empty, no `Delta_eff`, `far_field_vs_coex` = "not applicable (no coexistence line)". If the bulk
  control is not accepted, the run has NO headline number (`ref_flag` says why). Stage 4 orders such runs by dmu
  (columns `dmu`, `dmu_2`). To compare with your 300 K rows use `disegreg plot xref <results table> --quantity
  Gamma:20:r:x_bc` (quantity vs x_bc on a log axis), not `plot delta`.

## v0.3 additions (branch v0.3-dev, definition set D3 -- cell strain; docs/DEFINITIONS.md sections 18-25)
- Output files become `<run_id>_stage2_D3.csv` etc.; every D2 number in them is unchanged. What is new:
  far field per half (`c` of regions `B-` below and `B+` above the glide plane, without |z - z_gp| < 20 A), `half_ratio_B`,
  the symmetric far field `c_Bstar`, `tensile_half` (from atoms per (111) layer), Gamma vs the local half (ref `c_B_half`,
  R >= 40 A), the per-half order monitor (`monitor_*` in B-, B+, G-, G+), and in Stage 3 `cell_offset_check`, `Delta_eff`.
- Which number to quote: only rows with role `headline` (or `check`) -- under D3 they exist only for the PRIMARY
  reference: x_bc of an accepted stress-free (fixed pressure, 0 bar) bulk control; without one x_iso, and then column
  `ref_flag` says "short-isotherm reference". Rows vs c_B are `diagnostic`: never quote them as enrichments.
- New optional manifest fields: `x_coex` + `x_coex_error` + `x_coex_source` (solute fraction of the bulk at coexistence,
  same coexistence line as dmu_coex) -> column `far_field_vs_coex` (is the richer half supersaturated?); `tensile_half`
  (upper / lower / none, from your cell builder: the corrected cells have the UPPER half tensile) -> checked.
- Same-box control (Ni-Nb thread 11 "FULL" type: no dislocation, NVT at the runs' a_cell, same z faces): its manifest
  `cell_type: bulk_control_samebox` (+ `n_atoms`, `swap_attempts_per_atom_per_step`), and in every run
  `bulk_control_samebox: <its run_id>`. Keep the stress-free NPT control in `bulk_control`. The same-box value is reported
  as reference `x_sb` (role `reference_check`), never a headline.

## v0.2 additions (released with v0.2.0, 27 Nov 2026)
- **Definition set D2** (rev. 3, 26 Nov) is the default since v0.2.0: D1 unchanged + McLean core sites, hysteresis criterion, x_bc
  error, bulk-control acceptance, along-line spectrum, diagnostic-(iv) column (docs/DEFINITIONS.md sections 12-17). Output files are then
  `<run_id>_stage2_D2.csv` etc.; every D1 quantity in them equals the D1 value. `--definitions D1` gives the v0.1 outputs.
- **Bulk control runs**: write a manifest for the bulk-control cell itself with `cell_type: bulk_control` and `n_atoms: <atoms
  in the cell>` (character, frame, frame_source, z_gp, z_gp_source, x_ref_source, start_type are not needed) and name its run_id
  in the `bulk_control` field of every dislocation run at the same dmu. `disegreg analyse` takes bulk controls first and passes
  their x_bc on automatically (`--bulk-dir <folder>` if the bulk control was analysed into another folder).
  Both the bulk-control manifest and every run naming it state `swap_attempts_per_atom_per_step` (MC swap attempts per atom
  per MD step). Under D2 (rev. 3) EVERY bulk control, whatever its size, is accepted for x_bc only if its last MD step is
  >= 0.95 x the run's, its swap rate is within 10 % of the run's, it has the run's dmu and T, and it has >= 100 solute atoms
  in its interior; otherwise disegreg uses x_iso (and c_B) and writes the reason into the provenance. So run the bulk control
  at least as long as the dislocation run, with the same swap settings. A cell smaller than the dislocation cell (e.g. 32 000
  atoms) is accepted for x_bc under these rules, but does NOT count for diagnostic (iv) (does the dislocation-free crystal
  precipitate?).
- **rsync the MC stream together with the dumps.** Stage 3 takes the averaging window from the stream; snapshots later than the
  end of the stream are not used (v0.1.1 and v0.2 print a WARNING with their number).
- Across runs: `disegreg across <folder with *_stage3_D2.csv> --out stage4.csv [--sites sites.yaml]` (uptake exponent, McLean,
  bottom-up vs top-down). Plots: `disegreg plot gamma | timeseries | delta | uptake | regions | alongline ...`.
- Rows with `status = proposal` depend on the still undecided proposal P5 (ordered domains): do not quote them in the paper.
- Column `diagnostic_iv` of the results table (D2 section 17): "not tested" for every run without a bulk control -- then you
  cannot say whether the perfect crystal itself clusters or precipitates at that dmu; "not usable" with a smaller bulk control.
