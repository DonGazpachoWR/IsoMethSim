#!/bin/bash -l
#SBATCH --job-name=wp19_apa
#SBATCH --qos=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --array=1-80
#SBATCH --output=/home/adrianbe/tappas_bench/wp19/logs/apa_%A_%a.log
# File: run_apa_equiv.sbatch
# Purpose: One task of the WP19 3' end usage equivalence runs (2
#   generators x artefacts balanced and shifted x seeds 1 to 20, 3
#   samples per group), with the pools rebuilt by check_end_pools.R.
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17
set -euo pipefail
readonly B=/home/adrianbe/tappas_bench
readonly W="${B}/wp19"
readonly N_GROUP=3
# Global, so that the EXIT trap still sees it after main returns.
r_dir=""

main() {
  local i=$((SLURM_ARRAY_TASK_ID - 1))
  local gens=(py r)
  local arts=(balanced shifted)
  local gen="${gens[$((i / 40))]}"
  local art="${arts[$(((i / 20) % 2))]}"
  local seed=$((i % 20 + 1))
  local name="${gen}_${art}_s${seed}"
  r_dir="${W}/sims/apa_${name}"
  local out="${W}/out/apa/${name}"
  trap 'rm -rf "${r_dir}"' EXIT
  mkdir -p "${out}"
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  export PYTHONPATH="${B}/wp12/src:${B}/wp08/scripts:${B}/wp12/scripts"
  if [[ "${gen}" == "r" ]]; then
    R_LIBS="${W}/lib" "${B}/env_isa/bin/Rscript" "${W}/scripts/sim_end.R" \
      "${r_dir}" "${N_GROUP}" "${art}" "${seed}" "${W}/pools/end_pools.rds"
  fi
  "${B}/env/bin/python" -W ignore "${W}/scripts/apa_equiv.py" "${gen}" \
    "${N_GROUP}" "${art}" "${seed}" "${r_dir}" "${B}/wp12/pools" \
    "${B}/wp08/base" "${out}/stats.tsv"
  echo "DONE ${name}"
}

main "$@"
