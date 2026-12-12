# D4 regression (12 Dec 2026, M5)

Requirement (docs/DEFINITIONS.md, D4): for every run WITH a coexistence line, D4 gives every D3 number unchanged.

## What was run
`regression/d4/run_d4_regression.py` on the M5 (env `disegreg`, OVITO 3.17.2; every Stage-1 snapshot from the cache), three
passes over the same manifests, each `disegreg analyse` + `disegreg table` + `disegreg across`:
- `v030-D3`: disegreg v0.3.0 (git worktree of the tag), definition set D3 -- the reference;
- `new-D3`: branch v0.4-dev at 73ab365, D3 -- the code change alone;
- `new-D4`: the same code, D4 -- code + definition change.

Run sets:
- `demo`: the 59 runs of the v0.2 demo (examples/stage4/manifests: Nb-Au, Ni-Cu, TURLO), every snapshot; Stage 4 with the
  McLean sites (examples/stage4/sites.yaml);
- `mendelev`: the 14 Ni-Nb Mendelev2022-EAMFS runs of Nb-Au-AT-DISLOCS thread 07 that name a bulk control, with the
  7 controls of thread 11 (4 stress-free small8788 NPT controls, 3 same-box d0box controls), the projects' own manifests
  read as they are. In all 14 runs x_bc is accepted and primary; in 12 the same-box control x_sb is accepted too -- the real
  bulk-control path (sections 5, 15, 19, 20) is exercised.

Outputs (not in git): ~/Desktop/SIMULATIONS/DISEGREG-CACHE/D4-REGRESSION_2026-12/{v030-D3,new-D3,new-D4}/.
Times: run_log_summary.txt.

## Result
`regression/d4/check_d4_vs_d3.py` compares every row and every column (except definition_set, tool_version) of every
Stage-2, Stage-3 and Gamma(R) table, the results table and the Stage-4 table:

    237 tables, 563267 rows, 5776514 cells compared, 0 differences  (v030-D3 vs new-D4)
    237 tables, 563267 rows, 5776514 cells compared, 0 differences  (v030-D3 vs new-D3)

(check_v030-D3_vs_new-D4.txt, check_v030-D3_vs_new-D3.txt). The only differences are the added columns: `dmu`, `coex_line`
in the results table and `dmu`, `dmu_2` in the Stage-4 table. Unlike D2 -> D3, not even a role changes.

## After the regression
Two changes from the code review were made after these passes (commit after 73ab365), both outside the code path of a run
with a coexistence line: (1) a run WITHOUT a line and without an accepted bulk control now gets role "diagnostic" for EVERY
Gamma row, also against an accepted same-box control and for the local-half variant, each flagged (section 26.2, as
written); (2) `disegreg plot uptake` prints a note when it leaves out pairs without a Delta. 187 tests pass.

Runs WITHOUT a coexistence line have no real data yet (the SEG-HALF-TM Ni-Cu 0.5 T_m runs were submitted 12 Dec); they are
covered by the synthetic end-to-end test tests/test_no_coex_line.py. First real use: the Lee-Shim 1000 K d90 run.
