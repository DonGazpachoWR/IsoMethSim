#!/bin/bash -l
#SBATCH --job-name=wp19_meth
#SBATCH --qos=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --array=1-160
#SBATCH --output=/home/adrianbe/tappas_bench/wp19/logs/meth_%A_%a.log
# File: run_methyl_equiv.sbatch
# Purpose: One task of the WP19 methylation equivalence runs (2
#   generators x regimes bb and flat x profiles rrbs and lr x seeds 1
#   to 20, 6 samples per group).
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17
set -euo pipefail
readonly B=/home/adrianbe/tappas_bench
readonly W="${B}/wp19"
# Global, so that the EXIT trap still sees it after main returns.
r_dir=""
readonly N_GROUP=6

main() {
  local i=$((SLURM_ARRAY_TASK_ID - 1))
  local gens=(py r)
  local regimes=(bb flat)
  local profiles=(rrbs lr)
  local gen="${gens[$((i / 80))]}"
  local regime="${regimes[$(((i / 40) % 2))]}"
  local profile="${profiles[$(((i / 20) % 2))]}"
  local seed=$((i % 20 + 1))
  local name="${gen}_${regime}_${profile}_s${seed}"
  r_dir="${W}/sims/meth_${name}"
  local out="${W}/out/methyl/${name}"
  trap 'rm -rf "${r_dir}"' EXIT
  mkdir -p "${out}"
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  export PYTHONPATH="${B}/wp11/pytappas_0f73694/src:${B}/wp18p/scripts:${B}/wp18o/scripts:${B}/wp18n/scripts:${B}/wp18/scripts"
  if [[ "${gen}" == "r" ]]; then
    R_LIBS="${W}/lib" "${B}/env_isa/bin/Rscript" \
      "${W}/scripts/sim_methyl.R" "${r_dir}" "${N_GROUP}" "${regime}" \
      "${profile}" "${seed}"
  fi
  "${B}/env/bin/python" -W ignore "${W}/scripts/methyl_equiv.py" \
    "${gen}" "${N_GROUP}" "${regime}" "${profile}" "${seed}" "${r_dir}" \
    "${out}/stats.tsv"
  echo "DONE ${name}"
}

main "$@"
