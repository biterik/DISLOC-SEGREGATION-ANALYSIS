#!/bin/bash
# D3 regression, Zhou 2004 Ni-Au part (the round-2 snapshots exist only on cmmg). docs/REGRESSION_D3.md, part B.
# 4 runs x last 6 quenched snapshots = 24 dumps: Stage 1 (OVITO a-CNA, PTM, DXA; ~20 s each, cached afterwards) once,
# then Stage 2/3 with D2, D3 and D3 (w = 0). Estimated cost: < 1 h on 8 cores, ~ 4 core-h.
#SBATCH --job-name=disegreg-d3-zhou
#SBATCH --partition=s.cmmg
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/cmmc/ptmp/%u/DISEGREG-JOBS/slurm-logs/%x-%j.out

set -euo pipefail
module purge
P=/cmmc/ptmp/$USER
export OVITO_THREAD_COUNT=$SLURM_CPUS_PER_TASK OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export DISEGREG_CACHE=/u/$USER/PTMP/DISEGREG-CACHE TMPDIR=$P/tmp
mkdir -p "$DISEGREG_CACHE" "$TMPDIR"
cd $P/DISLOC-SEGREGATION-ANALYSIS
echo "branch $(git rev-parse --abbrev-ref HEAD) commit $(git rev-parse --short HEAD), host $(hostname), $(date -Is)"
$P/conda-envs/disegreg/bin/disegreg version
$P/conda-envs/disegreg/bin/python regression/d3/run_d3_regression.py cmmg --root $P --out $P/DISEGREG-JOBS/D3-REGRESSION
$P/conda-envs/disegreg/bin/python regression/d3/check_d3_vs_d2.py $P/DISEGREG-JOBS/D3-REGRESSION/D2 $P/DISEGREG-JOBS/D3-REGRESSION/D3
echo "done $(date -Is)"
