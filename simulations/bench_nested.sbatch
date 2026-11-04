#!/bin/bash
#SBATCH --job-name=bench-nested-sim
#SBATCH --array=0-7
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:45:00
#SBATCH --output=logs/%x_%A_%a.out
#
# Simulation and subgraph step of bench_nested (no Gurobi): one array task per scenario of
# make_scenarios.py --set nested. Each task simulates the scenario's seeds in order, checks
# them against the scenario's intent until 2 pass (at most 5 tries each), then builds and checks
# the union subgraph of each accepted seed (python bench_nested.py scenario NAME). Submit from
# simulations/:
#
#   cd ~/amplicon-allele-analysis/simulations && mkdir -p logs && sbatch bench_nested.sbatch
#
# BENCH_NESTED_ARGS adds options to every task's `scenario` command (unset: none), e.g.
#   BENCH_NESTED_ARGS="--accept 6 --candidates 30" sbatch --array=2,4,6,7 bench_nested.sbatch
#
# Then the RCK array: RCK results/bench_nested/bench_nested.sbatch. Finished steps are skipped,
# so resubmitting redoes only what is missing. Memory: an earlier count-level simulation peaked at
# 2.2 GB, subgraph construction at 0.8 GB; a task runs them one at a time.

set -euo pipefail
export PATH=/n/fs/yubi-iw/conda/envs/gurobi-env/bin:$PATH   # as RCK results/step_sweep/sweep.sbatch
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
SCENARIOS=($(python -c "import make_scenarios as m; print(' '.join(m.NESTED_SCENARIOS))"))
NAME=${SCENARIOS[$SLURM_ARRAY_TASK_ID]}
echo "== $NAME (task $SLURM_ARRAY_TASK_ID) on $(hostname)"
python -u bench_nested.py scenario "$NAME" ${BENCH_NESTED_ARGS:-} || { code=$?; echo "bench_nested.py exited with $code"; exit $code; }
