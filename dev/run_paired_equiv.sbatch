#!/bin/bash -l
#SBATCH --job-name=wp19_pair
#SBATCH --qos=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --array=1-160
#SBATCH --output=/home/adrianbe/tappas_bench/wp19/logs/pair_%A_%a.log
# File: run_paired_equiv.sbatch
# Purpose: One task of the WP19 paired-design equivalence runs against
#   wp18pp_sim.py (2 generators x donors 3 and 8 x conditions 2 and 3
#   x seeds 1 to 20; rho 0.015, 10 000 classes, no signal), evaluated
#   with bb_fit.py 1.2 of wp18pp.
# Usage: sbatch run_paired_equiv.sbatch [FIRST_SEED]
#   FIRST_SEED (default 1) shifts the 20 seeds, for extra replicates.
# Version: 1.1
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17
set -euo pipefail
readonly B=/home/adrianbe/tappas_bench
readonly W="${B}/wp19"
readonly RHO=0.015
readonly UNITS=10000
# Global, so that the EXIT trap still sees it after main returns.
r_dir=""

main() {
  local first_seed="${1:-1}"
  local i=$((SLURM_ARRAY_TASK_ID - 1))
  local gens=(py r)
  local donor_sizes=(3 8)
  local type_sizes=(2 3)
  local gen="${gens[$((i / 80))]}"
  local donors="${donor_sizes[$(((i / 40) % 2))]}"
  local types="${type_sizes[$(((i / 20) % 2))]}"
  local seed=$((i % 20 + first_seed))
  local name="${gen}_k${donors}_t${types}_s${seed}"
  r_dir="${W}/sims/pair_${name}"
  local out="${W}/out/paired/${name}"
  trap 'rm -rf "${r_dir}"' EXIT
  mkdir -p "${out}"
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  export PYTHONPATH="${B}/wp11/pytappas_0f73694/src:${B}/wp18pp/scripts"
  if [[ "${gen}" == "r" ]]; then
    R_LIBS="${W}/lib" "${B}/env_isa/bin/Rscript" \
      "${W}/scripts/sim_paired.R" "${r_dir}" "${donors}" "${types}" \
      "${RHO}" "${seed}" "${UNITS}"
  fi
  "${B}/env/bin/python" -W ignore "${W}/scripts/paired_equiv.py" "${gen}" \
    "${donors}" "${types}" "${RHO}" "${seed}" "${UNITS}" "${r_dir}" \
    "${out}/stats.tsv"
  echo "DONE ${name}"
}

main "$@"
