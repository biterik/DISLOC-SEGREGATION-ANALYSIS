# disegreg -- definitions (sets D1, D2, D3 and D4)

- **D1**, rev. 4 of 2026-11-24: final, released with disegreg v0.1.0 (and v0.1.1, same numbers). Sections 1-11.
- **D2**, rev. 3 of 2026-11-26 (Erik): D1 rev. 4 UNCHANGED + sections 12-17 (McLean core sites, hysteresis criterion, error of
  Gamma vs x_bc, bulk-control acceptance, along-line spectrum, diagnostic-(iv) status). Every D1 quantity is defined and computed identically in D2
  (D2.yaml repeats every D1 parameter value for value; tests/test_definitions.py, tests/test_manifest_stage2.py). Released
  with disegreg v0.2.0 (27 Nov 2026). Lines in sections 1-11 marked [D2] only point to the new sections.
- **D3**, rev. 1 of 2026-12-02 (Erik): D2 rev. 3 UNCHANGED + sections 18-25 (cell strain of the single-dislocation
  cells: per-half far field, reference roles, same-box control, Delta_eff, Gamma vs the local half, supersaturation flag,
  per-half order monitor, tensile half). Every D1/D2 quantity is computed identically in D3. Default from disegreg v0.3.0.
- **D4**, rev. 1 of 2026-12-12 (Erik): D3 rev. 1 UNCHANGED + section 26 (runs WITHOUT a coexistence line: manifest
  `coex_line: none`, bulk control required, Delta-dependent quantities "not applicable", Stage 4 ordered by dmu). Every
  D1/D2/D3 quantity of a run WITH a coexistence line is computed identically in D4. Default from disegreg v0.4.0.

Every number produced by `disegreg` carries the tool version (git hash) AND the definition-set label (D1, D2, ...).
A change to anything in this file creates a new label; the paper's Methods section quotes the label it used.
Open: [PROPOSAL v0.2] P5 (ordered-domain sizes) and P6 (the diagnostic-(iv) test), end of this file, not part of any
definition set.

Abbreviations: DXA = dislocation extraction algorithm (OVITO); a-CNA = adaptive common-neighbour analysis (OVITO);
CNA = common-neighbour analysis; PTM = polyhedral template matching; MD/MC = molecular dynamics / Monte Carlo;
SGC = semi-grand-canonical ensemble (fixed total atom number, fixed chemical-potential difference); SEM = standard error of the mean.

## 1. Input and conventions
- Input: QUENCHED (energy-minimised) snapshots only. Quenching moves atoms but swaps none, so compositions are those of the MD/MC state,
  while structure labels and DXA lines are free of thermal noise.
- Atom types: type 1 = host (Ni; Cu in TURLO Cu-Zr), type 2 = solute (Cu, Au, Nb, Al; Zr).
- Simulation frame: X = line direction (periodic), Y = in the glide plane, normal to the line (periodic), Z = glide-plane normal (non-periodic).
  The crystal directions of X, Y, Z are read from the cell-builder metadata via the run manifest, never typed in.
- Characters: d0 = screw, d30, d60, d90 = edge (angle between Burgers vector and line).
- Burgers vector b and line direction xi: taken from DXA in the simulation frame, rotated into the crystal frame; b and xi from the same segment;
  OVITO convention: left-hand start-finish (LH/SF, as stated in the OVITO manual), which gives the same b as the textbook
  right-hand finish-start (RH/FS, Hirth & Lothe) convention. b is reported with the line direction xi oriented along +X.
  The cell builders' nominal b (LEGO-TOOLS build_single_dislocation_cell.py; tests/data-generation/make_test_cell.py) is the
  NEGATIVE of the DXA b with xi = +X (checked 24 Nov: production d60 nominal 1/2[-1 1 0] -> DXA 1/2[1 -1 0]; test cell nominal
  1/2[1 -1 0] -> DXA 1/2[-1 1 0]). Concentrations do not depend on this sign; the paper states b and xi in the DXA convention.
- Lattice parameter a = the value the cell was built/scaled with, a_cell (manifest), used for all neighbour-shell cut-offs.
- Chemical-potential difference: dmu = mu_solute - mu_host (eV), stored in the manifest in THIS convention whatever sign the LAMMPS
  input uses (fix sgcmc in TURLO-REDO uses the opposite sign; the manifest records the conversion).
- Chemical-potential offset: Delta = (dmu - dmu_coex(T)) / kT. With dmu = mu_solute - mu_host a larger dmu means more solute, so
  Delta < 0: below coexistence (undersaturated), Delta > 0: supersaturated. The manifest states which coexistence line (incoherent bulk
  phase or coherent clustering line). File names such as "0.50kT-below-coex" correspond to Delta = -0.50.

## 2. Structure labels
- Region labels (fcc / hcp / other): a-CNA on the quenched snapshot. Parameter-free.
- Line detection: DXA with input structure fcc and OVITO's default parameters (recorded in D1.yaml). DXA does its own internal
  structure identification and does not use a preceding PTM or a-CNA result -- VERIFIED 2026-11-22 on Ni-Cu d60 (Lee-Shim MEAM,
  -0.25 kT, quenched step 830000, 568 280 atoms): the DXA lines are bit-identical with DXA alone, PTM -> DXA and a-CNA -> DXA, and the
  "Structure Type" read after PTM -> DXA equals DXA's own labels, not PTM's (it differs from a-CNA for 67 atoms, 0.012 %). The a-CNA
  labels are computed in a separate pipeline and are the only ones used for regions.
- Reproducibility (checked 24 Nov on one Ni-Cu ACE d90 snapshot, cmmg x86_64 vs M5 arm64, same OVITO 3.17.2 and parameters):
  positions, a-CNA and PTM labels bit-identical; DXA finds the same segments and Burgers vectors, one partial identical, the other
  displaced by 0.09 A on average (max 0.5 A, mean position 0.22 A, length 0.13 A). Line positions are therefore reproducible to a few
  tenths of an A; core concentrations of a single snapshot to ~1-2 %. Regression tests compare DXA-derived numbers with a tolerance.
  On ONE machine DXA is deterministic: four Stage-1 runs of the same snapshot on the M5 (23 and 24 Nov) gave bit-identical
  lines, so the cross-machine difference is floating-point arithmetic (x86_64 vs arm64), not thread order.
- Extra per-atom label, stored for every snapshot but NOT used for regions: PTM with the fcc, hcp, bcc and icosahedral templates,
  RMSD (root-mean-square deviation from the ideal template) cut-off 0.12. It distinguishes a core state with a definite local structure
  (e.g. the icosahedral Cu layer of the Cu-Zr complexion, which a-CNA calls "other") from a disordered core. [from TURLO-REDO feedback]

## 3. Distance to the line, r
### 3.1 From the DXA lines (default)
- r_DXA = shortest distance from an atom to the nearest DXA dislocation polyline, over ALL periodic images.
- Exact periodic treatment for triclinic cells: the polyline points are replicated by the full cell vectors (incl. the xy tilt) into the
  neighbouring images in X and Y, densified to 0.25 A spacing (max. error < 0.02 A at r >= 0.5 A), then queried with a non-periodic KD-tree
  (k-dimensional search tree).
- All DXA segments count (Shockley partials, perfect 1/2<110> segments, any other type); segment types and lengths are listed and
  non-Shockley segments flagged.

### 3.2 Line coverage [from TURLO-REDO feedback, modified]
- f_cov = fraction of the cell length L_x along X covered by at least one DXA segment (union of the segments' X intervals / L_x).
  Projected coverage, not total length / (2 L_x): a fully constricted line found as perfect segments has f_cov = 1, not 0.5.
- Also reported: f_Shockley = the same for Shockley segments only, and the total DXA length per type.

### 3.3 Fallback core axes from the structure [rev. 3]
- Line defect clusters: connected clusters of interior non-fcc atoms (a-CNA hcp + other + any other non-fcc label, 1st-shell
  connectivity, excluded layers of section 4 removed first -- otherwise free surfaces would be picked up).
  EVERY cluster that runs along the line counts: its core-type atoms ("other") occupy at least 50 % of the X slabs below (Erik 23 Nov).
  This keeps vacancies, isolated distorted solute sites and compact precipitates away from the line out, and gives a cell with two
  dislocations (dipole, e.g. TURLO t50 R1) two axes.
- One axis per such cluster: in X slabs of 5 A, the centroid (Y, Z) of the cluster's "other" atoms (core atoms, not the hcp ribbon);
  periodic in Y (minimum image around the circular mean, then the arithmetic mean); slabs without core atoms are interpolated;
  smoothed by a running mean over 3 slabs (periodic in X).
- r_axis = distance to all axes, same periodic-image treatment as 3.1 (diagnostic, always reported).
- Limitation: a coherent fcc precipitate is "fcc" and invisible to this fallback; DXA still sees the line in that case.

### 3.4 Distance actually used, and what is reported [rev. 3]
- Assignment of DXA to the axes: every DXA line point belongs to the cluster of its nearest interior non-fcc atom, if that atom is closer
  than the 1st-shell cut-off 0.854 a (else to none). Per cluster m and slab k: DXA coverage f_km = covered fraction of the slab (projected,
  as in 3.2, using only cluster m's DXA points).
- The axis of cluster m is ACTIVE only in the slabs where DXA covers less than half of the slab for that cluster, f_km < 0.5 (Erik 23 Nov).
  Where DXA has found the line, the axis is not used -- in a still-dissociated line the axis lies in the middle of the stacking fault, and
  using it there would turn fault atoms into core atoms.
- r, slab-wise: an atom whose X lies in an active slab of cluster m gets r = min(r_DXA, distance to axis m); every other atom r = r_DXA.
  (Slab-wise, not "distance to the active stretches": the end of a stretch would otherwise reach ~5 A into the neighbouring slab where
  DXA did find the partials.) Mode "polyline" if no slab is active, "mixed" otherwise ("axis" if there is no DXA line at all, "none" if
  there is neither a DXA line nor a line defect cluster).
- r_DXA and r_axis are BOTH computed for every snapshot, and Gamma(R) is reported under r_DXA and under r, so a time series that switches
  mode shows the size of the switch. Every snapshot records f_cov, f_Shockley, per cluster f_cov,m and the number of active slabs, and the mode.
- Glide-plane height z_gp: from the cell-builder metadata (manifest), checked against the median Z of the Shockley line points (or of
  the fallback axis); a difference larger than one (111) plane spacing is flagged.
- Regression pair: TURLO t50 R4 final (two complete Shockley partials, polyline mode) vs t50 R3 final (complexion, mixed mode), same cell
  and potential.

## 4. Regions (exclusive: every interior atom has exactly one code, so region excesses add up)
| code | name | definition |
|---|---|---|
| X | excluded | within 15 A of the lowest or highest atom in Z (fixed boundary layers or free surfaces) |
| C | core | r < 5 A |
| F | fault | a-CNA hcp, \|z - z_gp\| < 4 A, r >= 5 A (the stacking-fault ribbon; (111) spacing a/sqrt(3) ~ 2 A) |
| S | shell | 5 <= r < 10 A, not F |
| T | transition | 10 A <= r < R_far, not F |
| B | far field | r >= R_far, a-CNA fcc |
| O | far, other | r >= R_far, not fcc (reported; should be ~0) |
- R_far = 60 A (decided 22 Nov). Keeps ~75 % of the interior of the ~250 x 250 A cells (measured on Ni-Cu d60: 75.1 %).
- Precedence where two rows overlap: X > C > F > S, T > B, O. The table leaves open whether an hcp atom near the glide plane at
  r >= R_far is F or O; it is F (as for S and T). [confirmed by Erik 24 Nov; affects ~0 atoms, the fault ribbon ends well inside R_far]
- Optional extra column (not default): far_slab40 = a-CNA fcc, |z - z_gp| > 40 A, not X (the definition of the 21 Nov decks).
- Radial profile bins (A): 0-5, 5-10, 10-20, 20-40, 40-60, 60-80, 80-100, >= 100 -- the outer bins are the plateau check of the far field.

## 5. Reference composition x_ref
Order of preference, chosen per run in the manifest and always reported with its source:
1. x_bc: bulk control cell (no dislocation, same size, same dmu, same run length), interior atoms, time average with block-averaging error.
   [D2] Every bulk control needs >= 0.95 x the run's last MD step and the run's swap rate within 10 %; a smaller cell is
   accepted for x_bc, but not for diagnostic (iv): section 15. Error of Gamma vs x_bc: section 14.
2. x_iso: the potential's own bulk SGC isotherm x(dmu, T) of the perfect crystal (project data), used when
   (a) there is no bulk control at this dmu (reason recorded in the manifest), or
   (b) the bulk control holds too few solute atoms (expected solute count in its interior < 100, e.g. EAM-X Au at x ~ 1e-5).
   Caveat: x_iso gives the reference composition but NOT protocol diagnostic (iv) (does the dislocation-free crystal precipitate at this
   dmu?). For Delta > 0 (supersaturated) without a bulk control the results table marks diagnostic (iv) as "not tested". [rule (a) from
   TURLO-REDO feedback] [D2] "not tested" for every run without a bulk control, whatever Delta: section 17.
3. c_B, the in-cell far field: diagnostic only. The ratio c_B / x_ref is reported for every run; a ratio clearly different from 1 is a result
   (e.g. long-range elastic enrichment by the dislocation's pressure field, or a cell-size effect).
Reporting rule (Erik, 24 Nov): until a run has its bulk control, enrichments and Gamma are reported against BOTH c_B and x_iso,
and no ACE Ni-Cu enrichment is quoted in the paper before its bulk control has decided between the two. With c_B as the reference,
each snapshot uses its OWN c_B (same cell, same snapshot); E and Gamma are then averaged over the window like every other
quantity (Erik, 24 Nov; Gamma is linear in x_ref, so this differs from using the window mean of c_B only by a small covariance
term, and the error bar includes the scatter of c_B). Reason (regression 23 Nov):
c_B / x_iso = 0.91-0.98 for Lee-Shim MEAM, but 1.6-2.6 for ACE at -0.10 kT (core enrichment 213-590 depending on the reference)
and 0.5-0.85 for ACE at -0.50 kT. If the bulk control also shows the ACE bulk clustering, c_B is the right reference.

## 6. Composition quantities (per snapshot)
- c_k = N_sol,k / N_k for each region k and each radial bin; enrichment E_k = c_k / x_ref.
- Line excess Gamma(R) = [ N_sol(r < R) - x_ref N(r < R) ] / L_x, atoms per A of dislocation, with L_x = length of the periodic cell vector along
  the line (the whole dissociated dislocation, both partials together); interior atoms only, all structure labels.
  Decomposition: Gamma = Gamma_C + Gamma_F + Gamma_S + Gamma_T (same formula restricted to each region).
  Headline number (Erik, 24 Nov): Gamma(20 A) -- the core, fault ribbon and near shell (~180 atoms per A of line in the Ni cells);
  less noise and ~3x less sensitive to an error in x_ref than Gamma(40 A). The full curve Gamma(R), R = 5-60 A, goes into the
  supplement. For snapshots in which the fallback axis is active (DXA misses part of the line, e.g. core complexions), Gamma(40 A) is
  quoted as the robust check: it hardly depends on the distance definition (TURLO t50 R3: Gamma(40) 4.73 vs 4.77, Gamma(20) 3.80 vs 3.42).
- Partial separation: with exactly two Shockley partials, the Y distance between them in X bins of 5 A; mean and standard deviation along the line.
  In each bin, Shockley polylines closer than 2 A to each other (Y-Z plane) are pieces of the same partial (a partial split into
  several DXA segments) and are merged; a bin counts if exactly two partials remain. The number of valid bins is reported. [2 A confirmed by Erik 24 Nov]
- Stored per snapshot: the COUNTS N_k, N_sol,k (regions, radial bins, inside R; under r and r_DXA). x_ref is usually a time average from
  another run, known only later; c_k, E_k and Gamma follow from the counts for any x_ref.

## 7. Chemical order (per snapshot, per region of the central solute atom)
- Neighbour shells: 1st r < 0.854 a (midway between a/sqrt(2) and a; 12 neighbours), 2nd 0.854 a <= r < 1.112 a (midway between a and
  sqrt(3/2) a; 6 neighbours).
- Warren-Cowley parameter alpha_k = (p_k - c_ref) / (1 - c_ref), p_k = solute fraction among the k-th-shell neighbours of solute atoms.
  Reported with c_ref = x_ref and with c_ref = the region's own c_k. alpha = 0 random, < 0 solute avoids solute, > 0 solute clusters.
- 2nd-neighbour ratio R2 = <solute 2nd neighbours per solute> / (6 c_k): 1 random, 0 complete avoidance.
  Ordered reference values (every solute without solute 1st neighbours, at c = 0.25):
  L1_2 (fcc with the solute on the cube corners and Ni on the face centres, as Ni3Al): all 6 2nd neighbours solute, R2 = 4.
  D0_22 (the same arrangement with every second cube layer shifted, as Ni3V): 4 of 6, R2 = 2.7.
- alpha is undefined (reported as NaN) for c_ref = 0 or 1, e.g. a core that is entirely solute.
- Central solute atoms: interior atoms (not X); their neighbours: all atoms, including those of region X.
- Clusters: solute atoms connected by 1st-shell bonds. Reported per solute atom as the size of the cluster it belongs to, aggregated by that
  atom's region (no cluster-to-region assignment needed).
- Planned for v0.2: ordered-domain sizes (for Ni-Al, against the 2.7 nm L1_2 domains of Howard et al. 2025); along-line core composition in
  5 A bins with its Fourier spectrum (periodic array of particles vs continuous line state).
  [D2] The along-line composition and spectrum: section 16. Ordered domains: still [PROPOSAL v0.2] P5.

## 8. Time series, convergence, averages (per run)
- Primary drift signal: total solute count from the MC stream file (high time resolution); secondary: the Stage-2 quantities per snapshot.
- Drift test (rev. 4, Erik 24 Nov): over the last 30 % of the run, fit a straight line; the change across the window
  (slope x window length) is compared with its own standard error SE(change), taken from the block-averaging SEM of the detrended
  series (SE(change) = sqrt(12) x SEM for evenly spaced samples). "Flat" if |change| < 2 SE(change): a truly flat series passes 95 %
  of the time. A passed test means "no drift detected", not proof of convergence; diagnostic (v) (bottom-up vs top-down) is the
  stronger check.
- Block averaging (Flyvbjerg-Petersen): consecutive samples are grouped into ever longer blocks until the block means are uncorrelated;
  the SEM is taken from the scatter of those block means.
- Averaging window: the longest final stretch that passes the drift test, at least 30 % of the run; window start/end are reported.
- History: rev. 3 used the rule of the old Ni-Cu / Nb-Au scripts, "|change| < 2 x SEM". That passes a truly flat series only ~44 %
  of the time (tests/test_timeseries.py), because the change has its own, ~3.5x larger standard error. The old verdict is still
  computed and stored next to the new one, for comparison with the 21 Nov decks.
- A block-averaging estimate without a plateau (correlation time comparable to the window) is flagged: its SEM is a lower bound.

## 9. Across runs
- Uptake exponent between neighbouring offsets: n_up = Delta ln c_C / Delta ln x_ref, errors propagated.
  Independent-site (McLean) segregation gives n_up <= 1; n_up > 1 indicates cooperative uptake.
- McLean prediction: each core site i with 0 K segregation energy E_i (project tables) is occupied with theta_i, where
  theta_i / (1 - theta_i) = x_ref / (1 - x_ref) exp(-E_i / kT); predicted c_C = mean theta_i, compared with the measured c_C.
- Hysteresis: bottom-up vs top-down runs at the same Delta, compared with block-averaging errors.
- Output: one tidy long table (run, quantity, region, value, error, definition set, tool version).
- [D2] Which 0 K sites are core sites for the McLean prediction: section 12. When bottom-up and top-down are "different":
  section 13.

## 10. Provenance (in every output file)
Tool version (git hash), definition set, OVITO version (pinned), Python/numpy/scipy versions, SHA-256 of every input file, all parameters, host name.

## 11. What changes compared with the existing project scripts
| item | before | D1 |
|---|---|---|
| distance (Ni-Cu) | to the mean (y,z) of each line, periodic in y only | to the polyline, all images |
| distance (Nb-Au) | orthogonal periodic box (approximate for the tilted d0/d30/d60 cells) | exact triclinic images |
| far field (Ni-Cu) | r >= 80 A from the mean lines | r >= R_far from the polylines, fcc only |
| far field (Nb-Au) | fcc, > 40 A from the glide plane | r >= R_far (slab kept as optional column) |
| far field (TURLO) | > 60 A from every core | r >= R_far |
| structure (TURLO) | own conventional CNA, r_c = 3.14 A | a-CNA |
| structure (Ni-Cu) | "PTM" -- in fact DXA's internal labels (read after DXA; verified 22 Nov) | a-CNA |
| surface layers (TURLO) | 10 A | 15 A |
| shell (Nb-Au) | 5-10 A including hcp fault atoms | fault atoms only in F |
| core when DXA finds only part of the line | not handled (core atoms get a large r) | coverage f_cov + fallback axis (3.2-3.4) |
| z_gp | median Z of DXA points | cell-builder metadata, checked against DXA |
| 2nd-shell cut-off (Nb-Au) | 1.10 a | 1.112 a |
| reference | per-script (isotherm up-scan, in-cell far field) | x_ref hierarchy of section 5 |
Each change will be quantified on the regression runs (Nb-Au time-avg_07_2026-11-21.dat, Ni-Cu v6.2 enrichments).

## Revision log of this draft
- rev. 1 (22 Nov 18:20): first draft.
- rev. 2 (22 Nov): R_far = 60 A (Erik); dmu sign convention stated; TURLO-REDO feedback (docs/FEEDBACK_from-TURLO-REDO_2026-11-22.md):
  line coverage + fallback axis (coverage made projected, fallback restricted to core-type atoms and interior, both distances always
  reported, z_gp from builder metadata), x_iso also without a bulk control (with the diagnostic-(iv) caveat), PTM incl. icosahedral template as
  stored extra label. Proposed Gamma(20 A), Gamma(40 A) as headline numbers.
- rev. 3 (22 Nov, Erik accepted both proposals from the analysis-tool session): (1) the fallback axis is used only in the slabs where DXA
  misses the line (f_km < 0.5), not along the whole line -- otherwise mid-fault atoms of a partially found dissociated line become core;
  replaces the global switch "f_cov < 0.9 -> mixed"; (2) every line defect cluster that runs along the line (>= 50 % of the slabs) gets its
  own axis, not only the largest -- dipole cells; DXA points assigned to clusters by the nearest non-fcc atom. The axis is applied
  slab-wise (atoms in active slabs only), so it cannot reach into slabs where DXA found the line. Y centroid made exact
  (minimum image around the circular mean). Still label D1: no number has been produced with D1 yet.
  Same day: DXA parameters recorded (OVITO 3.17.2 defaults); the DXA-internal-labels question of section 2 verified (no change).
  23 Nov: Erik confirmed min_slab_fraction 0.5 and active_below_dxa_coverage 0.5 (values unchanged). Written down while implementing
  sections 4, 6, 7 (no value changed): region precedence (F before O) [CONFIRM]; merging of Shockley pieces for the partial
  separation, new parameter partial_merge_distance 2 A [CONFIRM]; counts stored per snapshot; alpha = NaN for a region with c = 0 or 1.
  23 Nov, section 8: drift-test criterion found statistically too strict -> PROPOSAL (not yet adopted; would be D2 or D1 rev. 4).
- rev. 4 (24 Nov, Erik): drift test |change| < 2 SE(change) adopted (section 8); x_ref reporting rule: both c_B and x_iso until the bulk
  control exists, no ACE Ni-Cu enrichment in the paper before it (section 5); headline Gamma(20 A), full Gamma(R) in the supplement,
  Gamma(40 A) as check where the fallback axis is active (section 6); region precedence F before O and partial_merge_distance 2 A
  confirmed (sections 4, 6). Documented: Burgers-vector sign relation between the cell builders and DXA, and the cross-machine DXA
  reproducibility (sections 1, 2). Label stays D1: no number for the paper has been produced with D1 yet.
  Same day: c_B as reference is taken per snapshot, not as a window mean (section 5); DXA deterministic on one machine
  (section 2). No value changed.
- final (24 Nov): D1 rev. 4 released with disegreg v0.1.0. Any further change creates D2.
- 25 Nov: D1 rev. 4 also released with disegreg v0.1.1 (a WARNING for snapshots after the end of the MC stream; no number changed).

---

# Definition set D2 (rev. 3, 26 Nov 2026): D1 rev. 4 + sections 12-17
Decided by Erik on 25 and 26 Nov 2026 (docs/OPEN-DECISIONS_v0.2.md, section 5) from the v0.2 proposals P1-P4 and the project question
E1, each as recommended, and section 17 (question N1). Sections 1-11 above are D2 too, unchanged. Parameter values:
`disegreg/definitions/D2.yaml` (sections mclean, hysteresis, bulk_control, alongline, diagnostic_iv). Every number of these sections carries the label D2 and
`status = definition`; computed with D1, the along-line quantities do not exist and Stage 4 gives only the uptake exponents
and the hysteresis differences.

## 12. McLean prediction: which 0 K sites are core sites (section 9; was P1)
- Input: a project's table of 0 K single-solute segregation energies E_i (one solute atom on site i of the relaxed 0 K pure-host
  cell with one dislocation; negative = attraction), sites identified by atom id, and that relaxed 0 K cell.
- Site i is a CORE site if its atom lies closer than 5 A (the core radius of section 4) to a DXA line of the relaxed 0 K cell
  (Stage 1 with the DXA parameters of section 2, all periodic images). The table is meant to cover one line period; entries that
  repeat an earlier site shifted by a whole line period along X are the same site and count once. The line period is taken
  from the 0 K cell's own lattice parameter.
- Predicted core concentration: c_C(McLean) = mean of theta_i over the TABULATED core sites (core sites of the 0 K cell without a
  table entry are left out), with theta_i / (1 - theta_i) = x_ref / (1 - x_ref) exp(-E_i / kT), for every reference x_ref of the
  run (c_B, x_iso, x_bc). Reported: c_C(McLean), measured c_C / c_C(McLean), and the local exponent of the prediction
  d ln c_C / d ln x_ref (<= 1).
- Coverage = tabulated core sites / core atoms per line period of the 0 K cell, always reported; below 90 % the rows are flagged
  (on 25 Nov: EAM-X Au d90, 47 % -- a corrected 0 K site table is requested from the Nb-Au project).
- Caveat (Ni-Cu thread 09, 4 Nov): many tabulated sites relax to the same deepest state because the partial glides to the solute;
  their E_i is not their own. The number of such "degenerate" sites is reported. Then c_C(McLean) is an upper bound.

## 13. Hysteresis criterion (section 9; was P2)
- Pairs: a bottom-up and a top-down run of the same run set at the same Delta (|difference| < 0.001). Seeded runs are not compared.
- Compared: Gamma(20 A) under r (every reference both runs have) and c_C. Difference d = up - down, error s = sqrt(SEM_up^2 +
  SEM_down^2) (block-averaging SEMs of the two windows).
- The two runs are DIFFERENT if |d| > 2 s (two independent normal errors: a false "different" in ~5 % of pairs). The difference
  and |d| / s are always reported, the verdict as 1 (different) / 0 (not different) / NaN (a value or its error missing).

## 14. Error of Gamma vs x_bc (section 5; was P3)
- The Stage-3 SEM of Gamma vs x_bc holds only the time scatter of the dislocation run; x_bc is one number with its own SEM.
- Total error quoted for Gamma(R) vs x_bc: sqrt(SEM_Gamma^2 + (N(r < R) / L_x x SEM(x_bc))^2) (Stage 4, row "Gamma_error_total";
  column error = the x_bc part alone).

## 15. Bulk-control acceptance: run length, swap rate, cell size (section 5; was question E1; Erik 25 Nov, rev. 3 26 Nov)
- EVERY bulk-control cell (any size: smaller, same size or larger than the dislocation cell; same dmu and T) is accepted for
  x_bc only if ALL of:
  1. its last MD step is >= 0.95 x the last MD step of the run (snapshots of both, Stage 3); a longer bulk control is
     accepted (a different run length is flagged);
  2. its swap attempts per atom per MD step agree with the run's within 10 % (|rate_bc / rate_run - 1| <= 0.10). Both
     manifests state the rate (field `swap_attempts_per_atom_per_step`, required for a bulk control and for every run that
     names one); a missing rate counts as failed;
  3. at least 100 solute atoms in its interior (section 5, 2b);
  and its size is recorded in its manifest (field `n_atoms`, required for `cell_type: bulk_control`; checked against the
  snapshots).
- If 1 or 2 fails: not accepted -- x_bc is reported as a diagnostic only, the run is referred to x_iso (and c_B) as without a
  bulk control (paper_flag where section 5 sets it), and the reason is written into the provenance (`x_bc.reasons`,
  `reference_rule`). Parameters: D2.yaml `bulk_control.min_run_length_fraction` 0.95, `swap_rate_tolerance` 0.10.
- A bulk control SMALLER than the dislocation cell is accepted for x_bc under the same rules 1-3 (rev. 2: these rules held
  for smaller cells only; rev. 3: for every bulk control).
- Every bulk control (any size): its manifest dmu and T must equal the run's (section 5: "same dmu"; compared within 1e-6 eV
  and 1e-6 K); otherwise, or if unknown, not accepted.
- A bulk control that is not accepted (any of the above, or fewer than 100 solute atoms, section 5 2b): its x_bc appears in the
  tables only under the reference label `x_bc_diagnostic` -- never role headline or check (role "diagnostic"), not used by
  Stage 4 (uptake exponent, McLean, hysteresis, x_bc error).
- A smaller cell is NOT used for protocol diagnostic (iv) (does the dislocation-free crystal precipitate at this dmu?), even
  when accepted for x_bc: a small cell has fewer nucleation sites and fits only smaller clusters (section 17: "not usable").
- Under D1 (section 5: "same size") a smaller cell is not a bulk control: x_bc is then reported as a diagnostic only; rules
  1 and 2 do not exist in D1 (a different run length is only flagged).

## 16. Along-line core composition and its spectrum (section 7; was P4)
Question: does the core hold a continuous line state (solute spread evenly along the line) or a periodic array of particles?
- Atoms: the core, region C (r < 5 A).
- Bins: n = round(L_x / 5 A) bins along X (actual width L_x / n, as the X slabs of 3.3). Per bin k: N_k core atoms, s_k core solute
  atoms; c = sum s_k / sum N_k; fluctuation d_k = s_k - c N_k.
- Dispersion index D = sum d_k^2 / ((1 - 1/n) sum N_k c (1 - c)): 1 for independent (binomial) placement, >> 1 for solute bunched
  into particles, < 1 for a more even than random spread.
- Spectrum S(q) = |sum_k d_k exp(-2 pi i q k / n)|^2 / (n Nbar c (1 - c)), q = 1 .. n/2 (wavelength L_x / q): mean 1 at every q
  for binomial placement. A periodic array of particles with spacing lambda gives a peak at q = L_x / lambda.
- Peak test: p = probability that binomial noise alone gives a peak this high, over the m modes (S(q) ~ exponential with mean 1
  for 0 < q < n/2; the mode q = n/2 of an even n has one degree of freedom, chi-squared with 1 degree of freedom);
  "periodic" if p < 0.01 in the WINDOW-AVERAGED spectrum: Stage 3 averages S(q) over the n_s snapshots of the window, takes the
  highest mode and its p under binomial noise for the mean of n_s independent snapshots (Gamma(n_s, 1/n_s) per mode,
  Gamma(n_s/2, 2/n_s) for q = n/2). Stage-3 rows alongline_window_S_max, _q_peak, _lambda_peak, _p_peak, _periodic (1/0),
  _n_eff. The per-snapshot peak values (alongline_S_max, _q_peak, _lambda_peak, _p_peak) stay in Stage 2 only; their window
  means are not reported.
- Correlated snapshots (rev. 3, Erik 26 Nov, question N3): the snapshots of one window are not independent, so n_s in the
  Gamma distributions above is replaced by the effective number of snapshots
  n_eff = n_s x (SEM_naive / SEM_block)^2,
  from the block averaging (section 8) of the core concentration c_C over the same window snapshots (SEM_naive = standard
  deviation / sqrt(n_s), SEM_block = the plateau value); n_eff is kept within [1, n_s]. If that block averaging reaches no
  plateau (always so for 2 or 3 snapshots), n_eff = 1 -- the test of a single snapshot -- and the run is flagged (Stage-3
  provenance `alongline_window.flag`; column sem_plateau = False on the alongline_window_* rows). One snapshot: n_eff = 1
  exactly, no flag. No new parameter (D2.yaml `alongline.n_eff_from`, `n_eff_without_plateau` record the rule).
- Limit: with L_x ~ 100 A and 5 A bins, wavelengths 10-100 A are resolved (q = 1 .. 10); particle spacings above L_x cannot be seen
  in one cell.

## 17. Diagnostic (iv) status (section 5; question N1, Erik 25 Nov)
- Diagnostic (iv) asks whether the dislocation-free crystal precipitates (or clusters) at this dmu; only a bulk control can
  answer it. The results table has a column `diagnostic_iv` (from the run's Stage-3 provenance):
  - "not tested": the run has no bulk control (none named, its table not found, x_bc only given on the command line, or the
    bulk control's size unknown) -- for EVERY Delta, not only Delta > 0 as in D1 section 5: ACE Ni-Cu forms Cu clusters in the
    perfect crystal also below coexistence.
  - "not usable: bulk control smaller than the dislocation cell" (section 15).
  - "bulk control available; test not yet defined ([PROPOSAL v0.2] P6)": a bulk control of the same size (or larger).
- The bulk control's own rows leave the column empty. With D1 the D1 rule applies ("not tested" only for Delta > 0).

## Revision log of D2
- rev. 1 (25 Nov 2026, Erik, given in the claude.ai design session): sections 12-16 from proposals P1-P4 and question E1, each
  as recommended on 24 Nov (P1 option 1; P2 factor 2; P3 as proposed; P4 5 A bins, core atoms only, p < 0.01; E1 option a).
  Sections 1-11 = D1 rev. 4, unchanged. P5 (ordered domains) not decided: stays a proposal until Ni-Al MD/MC data exist.
- rev. 2, same day (review of the v0.2 diff, no decision changed, the code made to follow sections 5, 15, 16 and 17): a
  rejected x_bc is a diagnostic only (label x_bc_diagnostic); same dmu and T checked; the section-16 test is computed on the
  window-averaged spectrum; diagnostic_iv under D1 with a smaller cell follows the D1 rule.
- rev. 2 (25 Nov, Erik): section 15 made exact (smaller bulk control: last MD step >= 0.95 x the run's, swap attempts per atom
  per MD step within 10 %, new manifest field; otherwise not accepted, x_iso, reason written). Question N1: section 17, column `diagnostic_iv`, "not tested" for every run without a bulk control
  (D1: Delta > 0 only); the test itself written as [PROPOSAL v0.2] P6. Still label D2: D2 is not released and no number
  for the paper has been produced with it. No D1 quantity changed.
- rev. 3 (26 Nov, Erik, question N3 and section 15): section 16 -- the window test uses the effective number of snapshots
  n_eff from the block averaging of c_C (option b of N3); without a plateau n_eff = 1, flagged. Section 15 -- the run-length
  (>= 0.95) and swap-rate (10 %) rules hold for EVERY bulk control, not only for smaller ones (D2.yaml keys renamed
  `min_run_length_fraction`, `swap_rate_tolerance`). Still label D2 (not released, no paper number made with it). No D1
  quantity changed.

---

# Definition set D3 (rev. 1, 2 Dec 2026): D2 rev. 3 + sections 18-25 (cell strain of the single-dislocation cells)
Decided by Erik on 2 Dec 2026 (17:24 CET) from the change request
`~/Desktop/SIMULATIONS/HANDOFF_2026-12-02_disegreg-D3-cell-strain-change-request_from-CELL-STRAIN.md` (items R1-R8), each as
proposed by the disegreg session (D3-1 ... D3-9). Sections 1-17 above are D3 too, unchanged: every D1 and D2 quantity is
defined and computed identically (D3.yaml repeats every D2 parameter value for value; tests/test_definitions.py,
tests/test_cellstrain.py). Parameter values: `disegreg/definitions/D3.yaml` (sections cell_strain, reference_roles,
bulk_control_samebox, order_monitor). Default definition set from disegreg v0.3.0 (D1 and D2 stay selectable).

Abbreviations: NPT = fixed pressure (here 0 bar, stress-free), NVT = fixed volume; x_coex = solute fraction of the bulk at
coexistence; logit(x) = ln(x / (1 - x)) (the quantity a stress or a chemical-potential shift moves linearly, see 18).

## Why: the strain built into the single-dislocation cells (facts of 2 Dec, CELL-STRAIN session notes)
- The cells are periodic along the glide direction Y with the AVERAGE period L0 - b_e/2 of the two half crystals (b_e = edge
  component of b). The half that lacks one b_e-thick slab is stretched by about +b_e/(2 L_y), the other half compressed by the
  same amount (edge cell +-0.50 %, 60 deg +-0.43 %, 30 deg +-0.25 %, screw 0). The stress is biaxial in the glide plane
  (normal stress ~ 0) and changes sign at the glide plane; it is the field of the periodic row of image dislocations and
  falls only as 1/L. A solute larger than the host goes to the tensile half (Zhou Au edge: x_up / x_low ~ 2.6).
- Within ~20-30 A of the line the stress is that of an isolated dislocation (core and fault unaffected); the artefact is
  the FAR FIELD, which is no longer one clean reference composition.
- Independently, a cell held at fixed volume at a lattice parameter different from the stress-free one carries a UNIFORM
  offset (large only for the old Zhou runs). Short 8788-atom isotherms are 2.5-4 % low near coexistence (Mendelev Nb).

## 18. Per-half far field and the symmetric far field c_B* (R1; D3-1)
- Half of an atom: lower if z < z_gp, upper if z >= z_gp (z_gp as in section 3.4). The far-field regions B and O of
  section 4 are split by half, WITHOUT the atoms of a band around the glide plane: B- = B with z < z_gp - w, B+ = B with
  z >= z_gp + w; likewise O-, O+. The band |z - z_gp| < w stays in B (and O): sections 4-6 are unchanged.
  w = 20 A (parameter `cell_strain.band_half_width`). Near the glide plane, between the image dislocations, the image field
  oscillates along Y; the band keeps those atoms out of the half averages. The regression reports w = 0 alongside (a copy
  of D3.yaml with w = 0, its own label), so the size of the band effect is visible.
- Per snapshot: N, N_sol and c of B-, B+, O-, O+; the half ratio c_B+ / c_B- and ln(c_B+ / c_B-); the logit difference
  logit(c_B+) - logit(c_B-); and the SYMMETRIC far field c_B*, defined by
      logit(c_B*) = [logit(c_B-) + logit(c_B+)] / 2.
  A strain that shifts the two halves by +-delta (in units of kT, a shift of the local chemical potential) moves
  logit(c) by +-delta, so c_B* cancels the antisymmetric half strain to first order at ANY concentration; in the dilute
  limit it is the geometric mean sqrt(c_B- c_B+) (difference: -0.2 % at x = 0.02, -1.4 % at x = 0.13, -2.0 % at x = 0.20
  for delta = 0.5). NaN if c_B- or c_B+ is 0 or 1 (logit undefined).
- These are diagnostics of the cell, never reference compositions (section 19).

## 19. Reference composition and the role of each reference (R2; D3-2; supersedes the ORDER of section 5)
Every reference keeps being computed as in sections 5 and 15 (the numbers of D2 do not change); what D3 adds is the ROLE of
each reference in the tables (column `role` for Gamma under r, and the new column `ref_flag`):
1. x_bc of an accepted STRESS-FREE bulk control at the same dmu and T (cell_type bulk_control: fixed pressure 0 bar or
   otherwise stress-free; section 15 rules unchanged) = the PRIMARY reference: Gamma(20 A) vs x_bc has role headline,
   Gamma(40 A) check, other R curve.
2. Without such a control: x_iso is the primary reference, flagged in `ref_flag` as "short-isotherm reference (bias near
   coexistence, D3 section 19)" -- short SGC isotherms are 2.5-4 % low near coexistence (Mendelev Nb, 2 Dec).
3. c_B (and c_B*, c_B-, c_B+) is NEVER a reference: the Gamma, E and alpha rows vs c_B are still written (identical to D2)
   but carry role "diagnostic". Reported as checks of the cell:
   - c_B* / x_ref = "uniform cell-offset check" (1 = no uniform offset), quantity `cell_offset_check`, for every reference;
   - c_B+ / c_B- = "half-strain check", quantity `half_ratio_B` (section 18).
- With an accepted x_bc, the rows vs x_iso also carry role "diagnostic". A rejected x_bc stays `x_bc_diagnostic` (section 15).
- The same-box control (section 20) is a secondary reference: role "reference_check" for its Gamma rows.
- The ACE Ni-Cu rule of section 5 stays: no ACE Ni-Cu enrichment in the paper before its bulk control.
- Stage 4 (section 9, D2 sections 12-14) is unchanged; its rows vs a diagnostic reference carry role "diagnostic".

## 20. Same-box bulk control (R3; D3-3)
- cell_type `bulk_control_samebox`: a cell WITHOUT dislocation held at fixed volume at the same lattice parameter and with
  the same z faces as the dislocation runs (e.g. Ni-Nb thread 11 "FULL": perfect Ni in the d0 cell box, NVT at a(x, T),
  same (111) boundary layers). It carries any UNIFORM cell offset of the runs, but no half strain, so enrichments against
  it cancel a uniform offset to first order. A run names it in the manifest field `bulk_control_samebox`.
- Accepted only if ALL of: the section-15 rules (run length >= 0.95 x the run's, swap rate within 10 %, >= 100 solute
  atoms in its interior, same dmu and T); the same a_cell as the run within 1e-5 A; the same z_boundary (fixed / free).
  [The box vectors themselves are NOT compared: a dislocation-free crystal cannot have the dislocation cell's period
  L0 - b_e/2 or its tilt b_s/2, and one control serves all four characters. Erik, 2 Dec 17:28.]
- Its window-mean interior solute fraction x_sb is reported as reference `x_sb` with role "reference_check"; never a
  headline; not used for diagnostic (iv) (it carries the offset stress) and not used by Stage 4. Not accepted:
  `x_sb_diagnostic`, role "diagnostic".

## 21. Effective offset Delta_eff (R4; D3-4)
- Delta_eff = Delta + ln(c_B* / x_bc), from the window means of c_B* and of the accepted x_bc; error from the two SEMs in
  quadrature (relative). Stage-3 quantity `Delta_eff` (ref x_bc); the manifest Delta stays unchanged, and so does the
  dmu_coex it is based on (manifest field dmu_coex_source names the coexistence line, e.g. Zhou vs D0_19).
- This is the DILUTE-LIMIT formula (x proportional to exp(dmu / kT)); rows where c_B* or x_bc exceeds 0.05 are flagged
  (`Delta_eff_nondilute` = 1). Figures state whether they use Delta or Delta_eff.
- Without an accepted x_bc there is no Delta_eff.

## 22. Gamma(R) against the local half (R5; D3-5)
- For R >= 40 A (`cell_strain.local_half_min_radius`) an extra variant
      Gamma_half(R) = [N_sol(r < R) - c_B- N_lower(r < R) - c_B+ N_upper(r < R)] / L_x,
  each atom counted against the far field of its own half (lower / upper by the sign of z - z_gp, no band), with the
  snapshot's own c_B- and c_B+ (as c_B in section 5). Quantity `Gamma`, ref `c_B_half`, role "half_variant", under r and
  r_dxa. Gamma(R <= 20 A) is not affected by the half strain (section "Why") and has no such variant.
- Stored per snapshot for every R: the per-half counts N_inside_lower / _upper, N_sol_inside_lower / _upper.

## 23. Supersaturation flag of the far field (R6; D3-6)
- Manifest fields (optional): x_coex (solute fraction of the bulk at coexistence at this T, on the same coexistence line
  as dmu_coex), x_coex_error, x_coex_source.
- Per run: the LARGER of the window means of c_B- and c_B+ (whichever half; no sign convention) is compared with x_coex,
  sigma = sqrt(SEM^2 + x_coex_error^2): "below" if c < x_coex - 2 sigma, "ABOVE" if c > x_coex + 2 sigma, else
  "within uncertainty". Column `far_field_vs_coex` of the results table; "not tested (no x_coex in the manifest)" without it.

## 24. Per-half order monitor (R7; D3-7; promotes the core of [PROPOSAL v0.2] P5)
- Sub-regions: B-, B+ (section 18) and the bands 20 <= |z - z_gp| < 40 A on either side, G- (lower) and G+ (upper)
  (interior atoms of every structure label; parameter `order_monitor.band`). [The decision named "the band 20-40 A"; it is
  reported per half because the monitor is about the half asymmetry.]
- Per snapshot and sub-region: N, N_sol, c; solute 1st and 2nd neighbours per solute atom (section 7 shells); the largest
  1st-shell solute cluster with an atom in the sub-region; the number of L1_2-like nuclei.
- L1_2-like nucleus (P5's ordered solute and domain, without its optional border and without the equivalent diameter, which
  stay [PROPOSAL v0.2] P5): a solute atom is ORDERED if it has 0 solute 1st neighbours and >= 4 of its 6 2nd neighbours are
  solute; ordered atoms connected by 2nd-shell bonds form a nucleus if there are >= 4 of them. A nucleus belongs to the
  sub-region of the majority of its atoms (none if the majority lies outside the sub-regions). Also reported: the fraction
  of the sub-region's solute atoms that are ordered.
- Trigger thresholds (e.g. Ni-Al thread 06's fallback) belong to the projects, not to disegreg.

## 25. Which half is tensile; provenance (R8; D3-8)
- Primary (no sign convention): the half that lacks the b_e slab has FEWER atoms per (111) layer. Interior atoms with
  |z - z_gp| > 15 A (`cell_strain.layer_min_distance`) are grouped into (111) layers per half (sorted z, a new layer at
  every gap > 0.3 a/sqrt(3)); the outermost layer of each half's list is dropped (it may be cut by the excluded region X);
  per half the MEDIAN atom count per layer. Tensile half = the half with the smaller median ("upper" / "lower"); "none" if
  the two medians differ by less than 1 atom (screw). Reported per snapshot: the two medians, their relative difference
  (n_lower - n_upper) / mean, and, with the frame, the expected |b_y| / L_y from the DXA total Burgers vector (b_y = its
  component along the glide direction Y in the simulation frame) and the sign of b_y.
- Optional manifest field `tensile_half` (upper | lower | none, e.g. from the cell builder): a disagreement with the layer
  count is flagged. The relation between the sign of the DXA b_y and the tensile half is recorded, not assumed.
- Provenance of every D3 output: definition label D3, z_gp (value and source), the tensile half and how it was found.

## Revision log of D3
- rev. 1 (2 Dec 2026, Erik, 17:24 CET): sections 18-25 from R1-R8 of the CELL-STRAIN change request, each as proposed
  (D3-1 ... D3-9): band w = 20 A with a w = 0 comparison in the regression; reference roles (x_bc headline, x_iso flagged,
  c_B diagnostic); same-box control as check reference; Delta_eff with the dilute flag; Gamma_half for R >= 40 A;
  far-field supersaturation flag on the larger half; per-half order monitor with the core of P5 promoted; tensile half
  from the layer counts. Added by the disegreg session (no value of Erik's changed): c_B* as the LOGIT mean (= the geometric
  mean of the change request in the dilute limit); the bands G-, G+ reported per half.
  Same day, section 20: the proposed rule "box vectors equal within 1e-4 A" replaced by "same a_cell within 1e-5 A and
  same z_boundary" -- the Ni-Nb FULL controls use the d0 box for all four characters, and no dislocation-free crystal can
  have the dislocation cell's box (Erik 17:28: ok).
  Observed the same day (preview on the M5's cached snapshots, regression/results/d3-preview/; no rule changed): in all 13
  non-screw cells (Mendelev Nb, Lee-Shim Cu; d30, d60, d90) the layer counts give the UPPER half as tensile, their
  relative difference equals |b_y| / L_y to 3-4 digits (0.50 / 0.87 / 1.00 %), and b_y of the DXA total Burgers vector
  (line sense +X) is POSITIVE; screw cells: equal counts, b_y = 0.

---

# Definition set D4 (rev. 1, 12 Dec 2026): D3 rev. 1 + section 26 (runs without a coexistence line)
Decided by Erik on 12 Dec 2026 from the change request
`~/Desktop/SIMULATIONS/HANDOFF_2026-12-12_disegreg-no-coexistence-line-change-request_from-SEG-HALF-TM.md` (items N1-N7),
workshop with the disegreg session the same evening. Sections 1-25 above are D4 too, unchanged: for every run WITH a
coexistence line every quantity is defined and computed identically (D4.yaml repeats every D3 parameter value for value;
tests/test_definitions.py; regression on the D3 regression set, regression/results/d4/). Parameter values:
`disegreg/definitions/D4.yaml` (section no_coexistence_line). Default definition set from disegreg v0.4.0 (D1-D3 stay
selectable; a `coex_line: none` manifest is refused by them).

## Why
The second-temperature campaign (SEG-HALF-TM) runs every Ni-X potential at T = 0.5 T_m. There, three Ni-Cu potentials
(Fischer2018-EAM 850 K, Onat2013-EAM 780 K, LeeShim2004-MEAM 1000 K) have NO first-order miscibility gap: T is at or above
the critical point (the highest temperature of the two-phase region), so Ni and Cu mix in any proportion. There is no
coexistence line, hence no dmu_coex and no offset Delta = (dmu - dmu_coex)/kT. These runs are defined by their bulk solute
fraction (the same bulk Cu fraction as the 300 K rows, Erik's decision H3 of SEG-HALF-TM), not by a distance to a line.
The same holds for any potential above its critical temperature and for any alloy with complete solubility.

## 26. Runs without a coexistence line (N1-N5)
1. Manifest (N1): `coex_line: none`. Then `dmu_coex`, `delta`, `x_coex`, `x_coex_error` and `x_coex_source` are absent
   (or null); a number in any of them is an error. `dmu_coex_source` stays required and holds the REASON (e.g. "no
   first-order gap at 850 K (POTENTIAL-AUDIT thread 13, HALF-TM-RUN-TABLE_2026-12-12.dat)"). The Delta consistency check
   of the manifest is skipped. The same applies to bulk-control and same-box-control manifests. A run with
   `coex_line: none` accepts only controls with `coex_line: none`, and a run with a line only controls with a line
   (checked when the run is analysed, as one more acceptance rule of section 15; pairs of two lines are not compared, as
   in D3). Schema 1 is unchanged; every existing manifest stays valid.
2. Reference (N2): a run with `coex_line: none` must name a bulk control and have `x_ref_source: bulk_control`
   (`isotherm` is refused). Reason: there is no line to judge the short-isotherm bias against, and near the critical
   point the bulk solute fraction reacts very strongly to dmu, so a short isotherm is even less reliable. Only an ACCEPTED
   x_bc (sections 5 and 15) can be the primary reference (section 19); x_iso, if given, is diagnostic. If the bulk control
   is not accepted (or its table is missing) the run has NO primary reference: every Gamma row has role "diagnostic"
   (no headline, no check), and `ref_flag` reads "no accepted bulk control (no coexistence line, D4 section 26)".
3. Not applicable (N3): Delta (results column `delta` empty), Delta_eff (section 21; not computed), the far-field
   supersaturation flag (section 23; `far_field_vs_coex` = "not applicable (no coexistence line)", code NaN) and the plot
   against Delta (such runs are left out, with a note). Everything else is computed as in D3: Gamma(R), enrichments vs
   x_bc, regions, per-half far field and c_B* with `cell_offset_check` = c_B* / x_bc (the part of Delta_eff that needs
   no line, ln(c_B* / x_bc), is its logarithm), order monitors, drift and window tests.
4. Diagnostic (iv) (N4): rule of section 17 unchanged. With item 2 every such run has a bulk control, so the column reads
   "bulk control available; test not yet defined ([PROPOSAL v0.2] P6)" (or "not usable" / "not tested" by the rules of
   sections 15 and 17). A missing Delta counts as "not above coexistence" (relevant only for the D1 rule, which cannot
   occur: D1-D3 refuse `coex_line: none`).
5. Stage 4 (N5): `coex_line` is a run-set key (unchanged), so runs without a line form their own sets. Inside such a set
   the runs are ordered and grouped by dmu / kT instead of Delta, with the same tolerance 1e-3 ("same offset" = same dmu
   within 1e-3 kT); the uptake exponent n_up = Delta ln c_C / Delta ln x_ref, the hysteresis comparison, the McLean
   prediction and the error of Gamma vs x_bc are otherwise unchanged (none of them uses Delta). The Stage-4 columns
   `delta`, `delta_2` stay empty for such rows; new columns `dmu`, `dmu_2` (eV) are written for EVERY Stage-4 row. Sets
   with a coexistence line are ordered and grouped by Delta exactly as in D3.
- Not a definition, recorded for completeness: the results table gets the columns `dmu` and `coex_line`, and
  `disegreg plot xref` plots a results quantity against a run's reference composition (default x_bc, log axis) -- the
  natural common abscissa of runs at different temperatures matched by bulk solute fraction.

## Revision log of D4
- rev. 1 (12 Dec 2026, Erik): section 26 from N1-N5 of the SEG-HALF-TM change request, each as proposed by the disegreg
  session in the workshop: N1 incl. the same-coex_line check of a run and its controls; N2 bulk control required, and
  without an accepted one no primary reference; N3; N4 (no new rule); N5 dmu ordering inside sets without a line, new
  columns dmu, dmu_2, with the plot option. N6: new label D4 (not D3 rev. 2: a released set is never changed). N7: release
  as disegreg v0.4.0.
  Same evening, after the code review (no value changed): 26.2 applied as written -- without an accepted bulk control EVERY
  Gamma row of a run without a line is "diagnostic", also against an accepted same-box control and the local-half variant.
  Erik 12 Dec: diagnostic (iv) stays as it is (sections 15, 17: decided by the cell size only, also when the bulk control is
  rejected for another reason such as a different dmu, T or coexistence line).

---

# [PROPOSAL v0.2] -- open proposals, NOT part of D1 or D2 (D3 section 24 took over P5's ordered solute and nucleus)
P1-P4 became sections 12-16 of D2 on 25 Nov (see above). Still open: P5 (ordered domains) and P6 (the diagnostic-(iv) test).
Every number that depends on them carries `status = proposal` in the output tables, and the results table refuses such a
number for role "headline". Parameter values of P5: `disegreg/definitions/proposals_v0.2.yaml` (label P-v0.2); P6 is text
only (no code yet). Options and demo numbers: docs/OPEN-DECISIONS_v0.2.md.

## P5. Ordered-domain sizes (section 7, "planned for v0.2"; Ni-Al vs Howard et al. 2025: 2.7 +- 0.6 nm)
- Ordered solute atom: no solute 1st neighbour and at least 4 of its 6 2nd neighbours solute (L1_2 Ni3Al: 0 and 6; D0_22: 0 and 4;
  random solution at x = 0.13: ~0.3 % of the solute atoms qualify).
- Domain: ordered solute atoms connected by 2nd-shell bonds, at least 4 of them; plus (option, recommended) the solute atoms that
  are 2nd neighbours of the domain but not ordered themselves -- the domain surface.
- Size: equivalent diameter d = (6 n a^3 / pi)^(1/3), n = solute atoms of the domain (L1_2: one solute atom per cube a^3).
- Region of a domain: the region code (section 4) of the majority of its atoms; per region: number of domains, mean and largest d,
  fraction of the region's solute that is ordered; the same for the bulk control (Howard: no domains away from dislocations).

## P6. The diagnostic-(iv) test: does the dislocation-free crystal precipitate? (section 5, D2 section 17; Erik's note 25 Nov)
- Input: a bulk control of the same size as the dislocation cell (D2 section 15: a smaller one is not usable), its window
  (Stage 3 of the bulk control, as for x_bc).
- (a) Clustering against a RANDOM ALLOY of the same composition -- NOT against the dislocation cell's far field (which may
  itself be affected by the dislocation, section 5 point 3). Reference: the same cell (same lattice, same N, periodic), solute
  placed at random with the bulk control's window-mean x_bc, many realisations (>= 200), the same 1st-shell cluster analysis
  as section 7. Compared per snapshot and over the window: fraction of isolated solute atoms, mean cluster size per solute
  atom, largest cluster. Proposal: "clusters" if the window-mean largest cluster exceeds the random alloy's 99th percentile, or
  the isolated fraction lies below its 1st percentile. Random-alloy numbers in a 32 000-atom fcc cell (20 x 20 x 20 cubic
  cells, 200 realisations): x = 0.0079: isolated 0.907 (= (1 - x)^12), largest cluster 99th percentile 4; x = 0.02: 0.786, 7;
  x = 0.05: 0.540, 13; x = 0.10: 0.284, 41 atoms. These depend on N (the largest cluster grows with cell size), which is why the
  reference must be built for the bulk control's own cell.
- (b) Composition drift of the bulk control: the drift test of section 8 (|change| < 2 SE(change) over the last 30 %) on its
  interior solute fraction x_bc(t). A bulk control that keeps taking up (or losing) solute has not reached the state that
  x_bc is meant to describe; precipitation in a supersaturated crystal shows up as a drift long before a cluster is large.
- Verdict: "no precipitation" only if (a) shows no clustering beyond random AND (b) is flat; "precipitates / clusters" if (a);
  "not converged" if only (b) fails. The numbers of (a) and (b) are always reported.
- Open choices: percentiles 99 / 1 (proposal) or 95 / 5; largest cluster or the whole cluster-size distribution (e.g. the
  number of clusters >= 5 atoms); 1st-shell clusters only (proposal) or also 2nd-shell order (alpha2) for ordering solutes.

