#!/usr/bin/env bash
# Compatibility entry point. Prefer: gold-gwas legacy plot --help
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec bash "${script_dir}/scripts/legacy/run_pyseer_plotting.sh" "$@"
