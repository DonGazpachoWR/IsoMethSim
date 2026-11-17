#!/bin/bash -l
#SBATCH --job-name=wp19_pools
#SBATCH --qos=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/home/adrianbe/tappas_bench/wp19/logs/pools_%j.log
# File: run_end_pools.sbatch
# Purpose: Rebuild the WP12 pools of 3' end metrics with
#   sqanti_end_pools(), compare them with those of wp12_pools.py and
#   save them for the APA equivalence runs.
# Version: 1.0
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-17
set -euo pipefail
readonly B=/home/adrianbe/tappas_bench
readonly W="${B}/wp19"
readonly CLS=/home/adrianbe/tappas_data/jetzinger2026/sqanti3_mm10/isoseq/jetzinger_isoseq_mm10_classification.txt

main() {
  mkdir -p "${W}/pools"
  R_LIBS="${W}/lib" "${B}/env_isa/bin/Rscript" \
    "${W}/scripts/check_end_pools.R" "${CLS}" "${B}/wp12/pools" \
    "${W}/pools/end_pools.rds"
}

main "$@"
