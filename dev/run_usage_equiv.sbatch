#!/bin/bash -l
#SBATCH --job-name=wp19_usage
#SBATCH --qos=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --array=1-160
#SBATCH --output=/home/adrianbe/tappas_bench/wp19/logs/usage_%A_%a.log
# File: run_usage_equiv.sbatch
# Purpose: One task of the WP19 equivalence runs: simulate a WP08
#   dataset with wp08_sim.py (py) or IsoMethSim (r), summarise it and run
#   the WP18 usage benchmark (wp18_sim.py) on it.
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17
set -euo pipefail
export PATH=/storage/apps/MINIFORGE3-24.11.2/bin:$PATH
readonly B=/home/adrianbe/tappas_bench
readonly W="${B}/wp19"
# Global, so that the EXIT trap still sees it after main returns.
sim_dir=""
readonly PY="${B}/env/bin/python"
readonly RSCRIPT="${B}/env_isa/bin/Rscript"
readonly TASKS="${W}/scripts/usage_tasks.tsv"

main() {
  local row=$((SLURM_ARRAY_TASK_ID + 1))
  local name gen n disp amb seed
  IFS=$'\t' read -r name gen n disp amb seed < <(sed -n "${row}p" "${TASKS}")
  sim_dir="${W}/sims/${name}"
  local out="${W}/out/usage/${name}"
  trap 'rm -rf "${sim_dir}"' EXIT
  mkdir -p "${out}"
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  export PYTHONPATH="${B}/wp18/src:${B}/wp08/scripts:${B}/wp09_joint/scripts:${B}/wp18/scripts"
  local start="${SECONDS}"
  if [[ "${gen}" == "py" ]]; then
    "${PY}" "${B}/wp18/scripts/wp08_sim.py" "${B}/wp08/base" "${sim_dir}" \
      --n "${n}" --disp "${disp}" --amb "${amb}" --seed "${seed}"
  else
    R_LIBS="${W}/lib" "${RSCRIPT}" "${W}/scripts/sim_usage.R" "${sim_dir}" \
      "${n}" "${disp}" "${amb}" "${seed}"
  fi
  echo "SIM ${name} $((SECONDS - start)) s"
  "${PY}" "${W}/scripts/usage_stats.py" "${sim_dir}" "${out}/stats.tsv" \
    "${gen}" "${n}" "${disp}" "${amb}" "${seed}"
  start="${SECONDS}"
  "${PY}" -W ignore "${B}/wp18/scripts/wp18_sim.py" "${sim_dir}" "${out}"
  echo "DONE ${name} $((SECONDS - start)) s"
}

main "$@"
