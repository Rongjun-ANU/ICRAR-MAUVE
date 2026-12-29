#!/bin/bash
# Regenerate the consolidation from the local read-only survey tree.
set -euo pipefail
cd "$(dirname "$0")"
: "${D1_TEMP:?Set D1_TEMP to an existing, writable, absolute scratch directory}"
[[ "$D1_TEMP" = /* && -d "$D1_TEMP" && -w "$D1_TEMP" ]] || exit 2
export PYTHONDONTWRITEBYTECODE=1 TMPDIR="$D1_TEMP" MPLCONFIGDIR="$D1_TEMP/mpl" MPLBACKEND=Agg
mkdir -p "$MPLCONFIGDIR" tables figures
python_bin="${D1_PYTHON:-/opt/miniconda3/envs/ICRAR/bin/python}"
"$python_bin" -c 'assert __debug__, "Verification requires Python assertions"'
for script in coverage sweep joint discs mock sensitivity inject matching sector verify figures typeset
do
    echo "Running $script"
    case "$script" in
        coverage|mock|sensitivity|inject|matching|sector|verify|figures)
            "$python_bin" -W error::RuntimeWarning "scripts/$script.py" --bins "$D1_TEMP/bins" ;;
        *)
            "$python_bin" -W error::RuntimeWarning "scripts/$script.py" ;;
    esac
done
