#!/bin/bash
#SBATCH --job-name=iw-allelic
#SBATCH --cpus-per-task=16
#SBATCH --mem=40G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
#
# bench_IW_allelic step 5 (no Gurobi): the 12 allelic-sibling cases (make_scenarios.py --set iw_allelic;
# RCK results/bench_IW_allele/PLAN.md item 1). Submit from simulations/:
#
#   mkdir -p logs && sbatch bench_IW_allelic.sbatch
#
# 1. dryrun: simulate and check candidate seeds of the scenarios in DRYRUN_SCENARIOS in parallel (one simulation
#    ~105 s, ~2 GB; already simulated seeds are reused), so step 2 rarely simulates;
# 2. scenario: per scenario, candidates in order until the strata quotas are met (2 clean + 2 reuse), then the
#    union subgraphs of the accepted seeds (bulk route);
# 3. --cnp rebuild: the multi-clone subgraphs (--clone-profiles truth --diag-labeling-groups block);
# 4. report, and check-shared against bench_IW_intpsi hard_S2_s15003 (same clones, proportions, phasing).
# Every step skips finished outputs, so the job can be resubmitted.
set -uo pipefail
export PATH=/n/fs/yubi-iw/conda/envs/gurobi-env/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
echo "== bench_IW_allelic on $(hostname), $(date)"
DRYRUN_SCENARIOS=${DRYRUN_SCENARIOS:-sib_mixed_mirror}
python -u bench_IW.py --set iw_allelic dryrun $DRYRUN_SCENARIOS --candidates ${DRYRUN_CANDIDATES:-24} --jobs 16
status=0
for s in sib_opp_mirror sib_opp_shared sib_mixed_mirror; do
    echo "== scenario $s, $(date)"
    python -u bench_IW.py --set iw_allelic scenario "$s" --candidates 60 || { echo "scenario $s exited $?"; status=1; }
done
echo "== multi-clone subgraphs, $(date)"
python -u bench_IW.py --set iw_allelic --cnp rebuild || status=1
python -u bench_IW.py --set iw_allelic --cnp report || status=1
python -u bench_IW.py --set iw_allelic check-shared --reference runs/bench_IW_intpsi/hard_S2_s15003 || status=1
echo "== done $(date), status $status"
exit $status
