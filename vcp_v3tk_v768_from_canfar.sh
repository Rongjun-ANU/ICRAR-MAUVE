#!/bin/zsh
# 2026-12-12: Fetch both project mass logs for 7000. Share the direct ARC
# transfer and SHA-256 checks with the Setonix script. No VOS registry needed.
set -eu
only_7000=0
if [[ "${1:-}" == --7000-only ]]; then only_7000=1; shift; fi
usage() {
    if (( only_7000 )); then
        echo "Usage: ./vcp_v3tk_v768_7000_from_canfar.sh [--dry-run] [7000] [GALID ...]"
    else
        echo "Usage: ./vcp_v3tk_v768_from_canfar.sh [--dry-run] [normal|7000] [GALID ...]"
        echo "Omit the run to select both normal and 7000."
    fi
    cat <<'HELP'
Without IDs, download the full sample from arc:projects/mauve/products.
7000 uses SFH16 mass maps and both mass_logs/GALID.log and GALID_SFH16.log.
The original 7000 mass map is only in the Setonix backup.
--dry-run prints the expected paths offline. Live runs require a CADC certificate
(cadc-get-cert -u RongjunHuang). Set CHECKSUM_PYTHON for a Python 3.6+ interpreter.
TRANSFER_JOBS sets parallel downloads (default 5, maximum 10, 0 selects 10).
HELP
}

# Offline previews use the same catalogue as the original Mac downloader.
# Live full-sample selections discover galaxy directories directly on CANFAR.
ALL_GALAXIES=(
    "IC3392" "NGC4064" "NGC4189" "NGC4192" "NGC4216" "NGC4222"
    "NGC4254" "NGC4293" "NGC4294" "NGC4298" "NGC4302" "NGC4321"
    "NGC4330" "NGC4351" "NGC4380" "NGC4383" "NGC4388" "NGC4394"
    "NGC4396" "NGC4405" "NGC4402" "NGC4419" "NGC4424" "NGC4450"
    "NGC4457" "NGC4501" "NGC4522" "NGC4535" "NGC4548" "NGC4567_8"
    "NGC4569" "NGC4579" "NGC4580" "NGC4606" "NGC4607" "NGC4654"
    "NGC4689" "NGC4694" "NGC4698"
)

typeset -aU runs ids
mode=--download
add_run() {
    case "$1" in
        7000|v3tk_v768_7000|v3tk_v7.6.8_7000) runs+=(7000) ;;
        normal|8900|768|v768|v3tk_v768|v3tk_v7.6.8)
            if (( only_7000 )); then echo "ERROR: only the 7000 run is supported" >&2; return 2; fi
            runs+=(normal) ;;
        *) echo "ERROR: unknown run: $1" >&2; return 2 ;;
    esac
}
while (( $# )); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        -n|--dry-run) mode=--dry-run ;;
        --run) (( $# >= 2 )) || { echo "ERROR: --run needs a run name" >&2; exit 2; }
            shift; add_run "$1" ;;
        --run=*) add_run "${1#--run=}" ;;
        7000|normal|8900|768|v768|v3tk_v768|v3tk_v7.6.8|v3tk_v768_7000|v3tk_v7.6.8_7000)
            add_run "$1" ;;
        *)
            galaxy="${1%_SFH16}"
            if [[ ! "$galaxy" =~ '^(IC[0-9]+|NGC[0-9]+(_[0-9]+)?)$' ]]; then
                echo "ERROR: invalid galaxy ID or option: $1" >&2
                exit 2
            fi
            ids+=("$galaxy") ;;
    esac
    shift
done
if (( only_7000 )); then runs=(7000); fi
if [[ "$mode" == --dry-run ]] && (( ! ${#ids[@]} )); then ids=("${ALL_GALAXIES[@]}"); fi
workers=${TRANSFER_JOBS:-5}
[[ "$workers" == <-> ]] || { echo "ERROR: invalid TRANSFER_JOBS" >&2; exit 2; }
if (( workers == 0 || workers > 10 )); then workers=10; fi
exec "${CHECKSUM_PYTHON:-python3}" "${0:A:h}/canfar_further_to_setonix.py" \
    --local "$mode" --jobs "$workers" "${runs[@]}" "${ids[@]}"
