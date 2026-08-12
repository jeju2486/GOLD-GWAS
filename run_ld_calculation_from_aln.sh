#!/usr/bin/env bash
# Compatibility entry point. Prefer: gold-gwas ld alignment --help
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec bash "${script_dir}/scripts/legacy/run_ld_calculation_from_aln.sh" "$@"
