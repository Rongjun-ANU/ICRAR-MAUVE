#!/usr/bin/env bash
# 2026-12-10: Run stellar-mass post-processing for the 7000 SFH16 products.
# Usage: ./Mass_7000_SFH16.sh [--dry-run] [--force] [GALID ...]
# Use --help for path options. An existing mass product is reused by default.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec bash "$script_dir/QC_ngist_v3tk_v768_7000_SFH16.sh" --mass-only "$@"
