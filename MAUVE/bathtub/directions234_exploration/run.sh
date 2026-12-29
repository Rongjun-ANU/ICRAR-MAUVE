#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
: "${D234_TEMP:?Use an existing absolute writable scratch directory}"
[[ "$D234_TEMP" = /* && -d "$D234_TEMP" && -w "$D234_TEMP" ]] || exit 2
export TMPDIR="$D234_TEMP" MPLCONFIGDIR="$D234_TEMP/mpl" MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
mkdir -p "$MPLCONFIGDIR" tables figures
python_bin="${D234_PYTHON:-/opt/miniconda3/envs/ICRAR/bin/python}"
"$python_bin" -c 'assert __debug__'
case "${1:-saved}" in
    full|models)
        for s in 2a/verify 2b/histories 3a/route_a 3b/component_ranks 4a/regulator 4b/disc
        do
            echo "Checking $s"
            "$python_bin" "researchers/$s.py"
        done
        if [[ "$1" == full ]]; then
            for s in 2b/footprint 3b/paper1 4b/line_test
            do
                echo "Checking $s"
                "$python_bin" "researchers/$s.py"
            done
        fi ;;
    saved) ;;
    *) echo 'Use saved, models or full'; exit 2 ;;
esac
for s in physics global_checks audit figures typeset inspect_pdf
do
    echo "Running $s"
    "$python_bin" "scripts/$s.py"
done
