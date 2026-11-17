#!/bin/bash -l
#SBATCH --job-name=wp19_pb
#SBATCH --qos=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --array=1-80
#SBATCH --output=/home/adrianbe/tappas_bench/wp19/logs/pb_%A_%a.log
# File: run_pseudobulk_equiv.sbatch
# Purpose: One task of the WP19 pseudobulk equivalence runs (2
#   generators x donors 3 and 6 x seeds 1 to 20).
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17
set -euo pipefail
readonly B=/home/adrianbe/tappas_bench
readonly W="${B}/wp19"
# Global, so that the EXIT trap still sees it after main returns.
r_dir=""

main() {
  local i=$((SLURM_ARRAY_TASK_ID - 1))
  local gens=(py r)
  local donor_sizes=(3 6)
  local gen="${gens[$((i / 40))]}"
  local donors="${donor_sizes[$(((i / 20) % 2))]}"
  local seed=$((i % 20 + 1))
  local name="${gen}_d${donors}_s${seed}"
  r_dir="${W}/sims/pb_${name}"
  local out="${W}/out/pseudobulk/${name}"
  trap 'rm -rf "${r_dir}"' EXIT
  mkdir -p "${out}"
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  export PYTHONPATH="${B}/wp12/src:${B}/wp08/scripts:${B}/wp12/scripts"
  if [[ "${gen}" == "r" ]]; then
    R_LIBS="${W}/lib" "${B}/env_isa/bin/Rscript" \
      "${W}/scripts/sim_pseudobulk.R" "${r_dir}" "${donors}" "${seed}"
  fi
  "${B}/env/bin/python" -W ignore "${W}/scripts/pseudobulk_equiv.py" \
    "${gen}" "${donors}" "${seed}" "${B}/wp08/base" "${r_dir}" \
    "${out}/stats.tsv"
  echo "DONE ${name}"
}

main "$@"
