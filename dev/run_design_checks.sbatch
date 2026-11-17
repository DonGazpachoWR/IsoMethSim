#!/bin/bash -l
#SBATCH --job-name=wp19_design
#SBATCH --qos=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --array=1-120
#SBATCH --output=/home/adrianbe/tappas_bench/wp19/logs/design_%A_%a.log
# File: run_design_checks.sbatch
# Purpose: One task of the WP19 checks of the new designs (simulators
#   methyl and usage x 6 checks x seeds 1 to 10), with design_checks.R.
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17
set -euo pipefail
readonly B=/home/adrianbe/tappas_bench
readonly W="${B}/wp19"

main() {
  local i=$((SLURM_ARRAY_TASK_ID - 1))
  local sims=(methyl usage)
  local checks=(time_recovery time_null blocks_recovery blocks_null
    paired_null two_null)
  local sim="${sims[$((i / 60))]}"
  local check="${checks[$(((i / 10) % 6))]}"
  local seed=$((i % 10 + 1))
  local out="${W}/out/design/${sim}_${check}_s${seed}.tsv"
  mkdir -p "${W}/out/design"
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  R_LIBS="${W}/lib" "${B}/env_isa/bin/Rscript" \
    "${W}/scripts/design_checks.R" "${W}/pkg/IsoMethSim" "${sim}" \
    "${check}" "${seed}" "${out}"
  echo "DONE ${sim} ${check} ${seed}"
}

main "$@"
