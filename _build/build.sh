#!/usr/bin/env bash
set -euo pipefail
#
# File: build.sh
# Purpose: Rebuild the IsoMethSim website on the gh-pages branch: the
#   pkgdown manual in manual/ and the data of the landing page in
#   assets/data/site-data.js, both from one commit of the package.
# Usage: _build/build.sh [package_repo] [commit]
#   package_repo  Local clone of IsoMethSim (default: ../IsoMethSim).
#   commit        Commit to document (default: HEAD). Uncommitted
#                 changes are never used, so the site matches GitHub.
# Version: 1.1
# Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
# Date: 2026-11-30

SITE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
readonly SITE_DIR
readonly BUILD_DIR="${SITE_DIR}/_build"
# Temporary export of the package, removed on exit.
WORK_DIR=""

#######################################
# Export one commit of the package to a temporary directory.
# Arguments:
#   $1 - repo (path): Local clone of IsoMethSim.
#   $2 - commit (string): Commit, branch or tag to export.
#   $3 - out_dir (path): Empty directory that receives the files.
# Outputs:
#   Writes the package files to out_dir.
# Returns:
#   (int) 0 on success, non-zero on failure.
#######################################
export_package() {
  local repo="$1"
  local commit="$2"
  local out_dir="$3"
  git -C "${repo}" archive --format=tar "${commit}" | tar -x -C "${out_dir}"
  mkdir -p "${out_dir}/man/figures"
  cp "${SITE_DIR}/assets/img/logo.svg" "${out_dir}/man/figures/logo.svg"
  cp "${BUILD_DIR}/_pkgdown.yml" "${out_dir}/_pkgdown.yml"
}

#######################################
# Build the pkgdown manual into manual/ of the site.
# Arguments:
#   $1 - pkg_dir (path): Exported package.
# Outputs:
#   Replaces SITE_DIR/manual; pkgdown logs to stdout.
# Returns:
#   (int) 0 on success, non-zero on failure.
#######################################
build_manual() {
  local pkg_dir="$1"
  rm -rf "${SITE_DIR}/manual"
  Rscript -e "pkgdown::build_site('${pkg_dir}', preview = FALSE,
    install = TRUE, new_process = FALSE,
    override = list(destination = '${SITE_DIR}/manual'))"
  # pkgdown follows the system colour scheme when the reader has not
  # chosen one; the site opens in light mode instead.
  local switch_js="${SITE_DIR}/manual/lightswitch.js"
  local system_default="return window.matchMedia('(prefers-color-scheme: \
dark)').matches ? 'dark' : 'light'"
  if ! grep -qF "${system_default}" "${switch_js}"; then
    echo "Default theme not found in ${switch_js}" >&2
    exit 1
  fi
  sed -i "s|${system_default}|return 'light'|" "${switch_js}"
}

main() {
  local repo="${1:-${SITE_DIR}/../IsoMethSim}"
  local commit="${2:-HEAD}"
  if [[ ! -d "${repo}/.git" && ! -f "${repo}/.git" ]]; then
    echo "Not a git repository: ${repo}" >&2
    exit 1
  fi
  WORK_DIR="$(mktemp -d)"
  trap 'rm -rf "${WORK_DIR}"' EXIT
  export_package "${repo}" "${commit}" "${WORK_DIR}"
  build_manual "${WORK_DIR}"
  python3 "${BUILD_DIR}/make_site_data.py" "${WORK_DIR}" \
    "${SITE_DIR}/assets/data/site-data.js"
  echo "Built the site from ${commit} ($(git -C "${repo}" rev-parse \
    --short "${commit}"))."
}

main "$@"
