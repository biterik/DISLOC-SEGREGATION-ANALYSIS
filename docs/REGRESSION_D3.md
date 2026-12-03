# Regression of definition set D3 -- step by step (Erik runs every command)

D3 (docs/DEFINITIONS.md sections 18-25) must (1) give every D2 number unchanged and (2) reproduce the half-crystal numbers
the projects measured on 2 Dec 2026. The script `regression/d3/run_d3_regression.py` analyses the same snapshots with D2,
D3 and D3 with band w = 0, and prints c_B- (below the glide plane), c_B+ (above), their ratio, the symmetric far field
c_B*, the tensile half and the atoms per (111) layer of each half next to the projects' numbers.
It only READS the simulation folders; it writes manifest copies and tables into the output folder you give it.

A preview of part A ran on 2 Dec from the M5's cached Stage-1 data (regression/results/d3-preview/): 0 differences in
144 544 D2 cells; the Mendelev ratios and the layer-count strain reproduce. Parts A and B below are the official runs.

## A. M5 -- Mendelev Nb (12 runs) and Lee-Shim Cu (4 runs), latest snapshot on the Mac (~2 minutes)

App: Terminal on the M5. Copy each block as it is. (No comments after the commands: zsh would pass them on as arguments.)

```bash
cd /Users/e.bitzek/DEVEL/DISLOC-SEGREGATION-ANALYSIS
git status
conda activate disegreg
pip install --no-deps -e /Users/e.bitzek/DEVEL/DISLOC-SEGREGATION-ANALYSIS
disegreg version
python -m pytest -q
```
What each line does / shows:
- `git status`: first line must read: On branch v0.3-dev
- `conda activate disegreg`: the environment of v0.1 / v0.2 (OVITO 3.17.2)
- `pip install --no-deps -e /Users/e.bitzek/DEVEL/DISLOC-SEGREG`: makes sure the env uses THIS folder
- `disegreg version`: disegreg 0.3.0.dev0  definition set D3 (rev. 1 ...)
- `python -m pytest -q`: ends with "... passed" and no "failed" (158 tests run without OVITO; more with it)

```bash
python /Users/e.bitzek/DEVEL/DISLOC-SEGREGATION-ANALYSIS/regression/d3/run_d3_regression.py mac \
    --root /Users/e.bitzek/Desktop/SIMULATIONS \
    --out  /Users/e.bitzek/Desktop/SIMULATIONS/DISEGREG-CACHE/D3-REGRESSION_2026-12
python /Users/e.bitzek/DEVEL/DISLOC-SEGREGATION-ANALYSIS/regression/d3/check_d3_vs_d2.py \
    /Users/e.bitzek/Desktop/SIMULATIONS/DISEGREG-CACHE/D3-REGRESSION_2026-12/D2 \
    /Users/e.bitzek/Desktop/SIMULATIONS/DISEGREG-CACHE/D3-REGRESSION_2026-12/D3
```

What you should see:
- "skipped (no dumps here)" for the two Lee-Shim 0.05 kT runs (no snapshots on the Mac); "16 manifests".
- WARNING lines "snapshots are later than the end of the mc_stream" for the Mendelev runs: the MC-stream copies on the Mac
  are older than the latest dumps; this concerns only the Stage-3 window, not the per-snapshot halves compared here.
- A table ending with lines like
  `D3  mdmc300K_d90_Mendelev2022-EAMFS_0.25kT-...  2890000  0.06413  0.07720  1.204  0.07039  1.0 4800.0/4752.0  1.21-1.27`
  (columns: set, run, MD step, c_B-, c_B+, up/low, c_B*, tensile half (1 = upper, 0 = none), atoms per layer lower/upper,
  the project's number). Expected: up/low 0.99-1.01 (d0), ~1.10-1.12 (d30), ~1.18-1.21 (d60), ~1.20-1.26 (d90);
  tensile 1 for d30/d60/d90 and 0 for d0; layer counts 4640/4640 (d0), 4800/4776 (d30), 4640/4600 (d60), 4800/4752 (d90).
- The check ends with `48 tables, 144544 D2 cells compared, 0 differences` and three lines "role change (D3 section 19),
  ref c_B: ... -> 'diagnostic'" (intended). Exit code 0.

## B. cmmg -- Zhou 2004 Au, 0.25 kT, 4 characters, last 6 round-2 snapshots (~4 core-h)

The branch must first be on GitHub. App: Terminal on the M5:
```bash
cd /Users/e.bitzek/DEVEL/DISLOC-SEGREGATION-ANALYSIS
git push -u origin v0.3-dev
```
What each line does / shows:
- `git push -u origin v0.3-dev`: creates the branch v0.3-dev on GitHub (main is not touched)
Then in the Terminal logged in to cmmg (login node; only git and sbatch here):
```bash
cd /cmmc/ptmp/$USER/DISLOC-SEGREGATION-ANALYSIS
git fetch origin && git checkout v0.3-dev && git pull
mkdir -p /cmmc/ptmp/$USER/DISEGREG-JOBS/slurm-logs
sbatch /cmmc/ptmp/$USER/DISLOC-SEGREGATION-ANALYSIS/regression/d3/d3-regression-zhou-cmmg.slurm
```
`sbatch` answers `Submitted batch job <number>`. After < 1 h the log
`/cmmc/ptmp/$USER/DISEGREG-JOBS/slurm-logs/disegreg-d3-zhou-<number>.out` ends with `done <date>`; before that it shows
the same kind of table as part A for the 4 Zhou runs x 6 snapshots, with the project's numbers in the last column
(low/up 0.022/0.022, 0.0171/0.0273, 0.0137/0.0318, 0.0130/0.0334 for d0/d30/d60/d90; geometric mean 0.0208-0.0220),
and `... 0 differences`. The per-snapshot table: `/cmmc/ptmp/$USER/DISEGREG-JOBS/D3-REGRESSION/d3_halves_cmmg.csv`.
Tell me the job number when it is done; I read the results through the cmmg mount.

Expected differences to the projects' numbers (both parts): the projects took ALL atoms with |z - z_gp| > 20 A (12 slabs
or two halves); D3's B-/B+ take only fcc atoms at r >= 60 A from every line image, outside the 20 A band. The halves are
flat (one stress per half), so the two agree within the counting noise of one snapshot; the Zhou d0 cell and the screw
cells in general must give equal halves.
