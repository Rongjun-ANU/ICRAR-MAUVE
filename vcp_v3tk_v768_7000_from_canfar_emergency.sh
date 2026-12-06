#!/bin/zsh

# 2026-12-06: Download the mixed 7000/SFH16 products from personal CANFAR storage.
# Reuse the standard downloader's fresh SHA-256 check and staged installation.

usage() {
    cat <<'USAGE'
Usage: ./vcp_v3tk_v768_7000_from_canfar_emergency.sh [--dry-run] [7000] [GALID ...]

Download the mixed regular 7000 and 7000_SFH16 products from
arc:home/RongjunHuang/ICRAR/further/v3tk_v7.6.8_7000 into local ICRAR/further.
With no galaxy IDs, select all 39 catalogued cube IDs.
--dry-run prints source and destination paths without contacting CANFAR.

For live downloads, use an active CADC certificate (cadc-get-cert -u RongjunHuang).
TRANSFER_JOBS sets the file-worker limit (default 40; 0 uses all slots).
CHECKSUM_PYTHON overrides the interpreter used by the checksum helper.
USAGE
}

readonly LOCAL_BASE="${0:A:h}/further"
readonly REMOTE_PRODUCT_ROOT="arc:home/RongjunHuang/ICRAR/further"
readonly RUN_SUBDIR="v3tk_v7.6.8_7000"

ALL_GALAXIES=(
    "IC3392" "NGC4064" "NGC4189" "NGC4192" "NGC4216" "NGC4222"
    "NGC4254" "NGC4293" "NGC4294" "NGC4298" "NGC4302" "NGC4321"
    "NGC4330" "NGC4351" "NGC4380" "NGC4383" "NGC4388" "NGC4394"
    "NGC4396" "NGC4405" "NGC4402" "NGC4419" "NGC4424" "NGC4450"
    "NGC4457" "NGC4501" "NGC4522" "NGC4535" "NGC4548" "NGC4567_8"
    "NGC4569" "NGC4579" "NGC4580" "NGC4606" "NGC4607" "NGC4654"
    "NGC4689" "NGC4694" "NGC4698"
)

typeset -aU GALAXIES
DRY_RUN=0

validate_run() {
    case "$1" in
        7000|v3tk_v768_7000|v3tk_v7.6.8_7000) return 0 ;;
        *) echo "ERROR: only the 7000 run is supported: $1" >&2; return 2 ;;
    esac
}

while (( $# )); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        -n|--dry-run) DRY_RUN=1 ;;
        --run)
            if (( $# < 2 )); then
                echo "ERROR: --run requires a run name" >&2
                exit 2
            fi
            shift
            validate_run "$1" || exit 2
            ;;
        --run=*) validate_run "${1#--run=}" || exit 2 ;;
        7000|v3tk_v768_7000|v3tk_v7.6.8_7000) ;;
        *)
            galaxy="${1%_SFH16}"
            if [[ ! "$galaxy" =~ '^(IC[0-9]+|NGC[0-9]+(_[0-9]+)?)$' ]]; then
                echo "ERROR: invalid galaxy ID or option: $1" >&2
                exit 2
            fi
            GALAXIES+=("$galaxy")
            ;;
    esac
    shift
done

if (( ! ${#GALAXIES[@]} )); then
    GALAXIES=("${ALL_GALAXIES[@]}")
fi

TRANSFER_JOBS=${TRANSFER_JOBS:-40}
if [[ "$TRANSFER_JOBS" != <-> ]]; then
    echo "ERROR: TRANSFER_JOBS must be a non-negative integer" >&2
    exit 1
fi

queue_product() {
    local remote_file="$REMOTE_PRODUCT_ROOT/$RUN_SUBDIR/$1"
    local local_file="$LOCAL_BASE/${2:-$RUN_SUBDIR/$1}" record
    if (( DRY_RUN )); then
        printf '%s -> %s\n' "$remote_file" "$local_file"
        return
    fi
    record=$(mktemp "$checksum_dir/pending.XXXXXXXX") || return 1
    printf '%s\0' "$remote_file" "$local_file" > "$record"
}

queue_downloads() {
    local galaxy product log_dir run_id
    for galaxy in "${GALAXIES[@]}"; do
        run_id="${galaxy}_SFH16"
        for product in CONFIG LOGFILE "${run_id}_sfh_maps.fits" \
            "${run_id}_sfh_weights.fits" "${run_id}_spatial_binning_maps_further.fits"; do
            queue_product "$run_id/$product" || return 1
        done
        queue_product "mass_logs/$run_id.log" "QC/logs_SFH16/${run_id}_mass.log" || return 1
        for product in "${galaxy}_mask.fits" "${galaxy}_kin_maps.fits" \
            "${galaxy}_gas_bin_maps_further.fits" "${galaxy}_proxy_EW_maps_further.fits"; do
            queue_product "$galaxy/$product" || return 1
        done
        for log_dir in mass_logs sfr_logs proxy_ewha_logs; do
            queue_product "$log_dir/$galaxy.log" || return 1
        done
    done
}

run_queue() {
    xargs -0 -n 3 -P "$TRANSFER_JOBS" bash -c '
    if [ "$#" -ne 3 ]; then
        echo "ERROR: incomplete download queue entry" >&2
        exit 1
    fi
    remote_file=$1
    local_file=$2
    source_hash=$3
    local_hash() {
        local value
        if command -v sha256sum >/dev/null 2>&1; then
            value=$(sha256sum < "$1") || return 1
        else
            value=$(shasum -a 256 < "$1") || return 1
        fi
        printf "%s\n" "${value%% *}"
    }

    if [[ ! "$source_hash" =~ ^[0-9a-f]{64}$ ]]; then
        echo "ERROR: invalid SHA-256 in the download queue for $remote_file" >&2
        exit 1
    fi
    if [ -f "$local_file" ] && target_hash=$(local_hash "$local_file") && [ "$target_hash" = "$source_hash" ]; then
        echo "Verified existing file, skipping: $local_file (SHA-256)"
        exit 0
    fi

    target_dir=${local_file%/*}
    mkdir -p -- "$target_dir" || exit 1
    stage_dir=$(mktemp -d "$target_dir/.vcp_download.XXXXXXXX") || exit 1
    trap "rm -rf -- \"\$stage_dir\"" EXIT
    trap "exit 1" HUP INT TERM
    staged_file=$stage_dir/${local_file##*/}
    if ! vcp -v "$remote_file" "$staged_file"; then
        echo "ERROR: download failed for $remote_file" >&2
        exit 1
    fi
    if ! target_hash=$(local_hash "$staged_file"); then
        echo "ERROR: could not hash the staged download for $remote_file" >&2
        exit 1
    fi
    if [ "$source_hash" != "$target_hash" ]; then
        echo "ERROR: SHA-256 checksum mismatch for $remote_file (CANFAR $source_hash, download $target_hash)" >&2
        exit 1
    fi
    if [ -d "$local_file" ] || ! mv -f -- "$staged_file" "$local_file"; then
        echo "ERROR: could not install verified file at $local_file" >&2
        exit 1
    fi
    echo "Downloaded and verified: $local_file (SHA-256 $target_hash)"
' _
}

resolve_checksum_python() {
    local vcp_path vcp_header vcp_python candidate
    local -a candidates
    if [ -n "${CHECKSUM_PYTHON:-}" ]; then
        candidates=("$CHECKSUM_PYTHON")
    else
        if vcp_path=$(whence -p vcp) && IFS= read -r vcp_header < "$vcp_path"; then
            vcp_python=${vcp_header#\#!}
            if [[ "$vcp_header" == '#!/'* && "${vcp_python:t}" == python* && -x "$vcp_python" ]]; then
                candidates+=("$vcp_python")
            fi
        fi
        candidates+=(python3)
    fi
    for candidate in "${candidates[@]}"; do
        if "$candidate" -c 'import requests, vos' >/dev/null 2>&1; then
            printf '%s\n' "$candidate"
            return 0
        fi
    done
    echo "ERROR: no checksum Python with requests and vos. Set CHECKSUM_PYTHON to the Python in your CADC environment." >&2
    return 1
}

if (( DRY_RUN )); then
    queue_downloads
    exit $?
fi

set -o pipefail
checksum_dir=$(mktemp -d "${TMPDIR:-/tmp}/vcp_canfar_checksums.XXXXXXXX") || exit 1
checksum_pid=
cleanup() {
    if [[ -n "$checksum_pid" ]]; then
        kill -TERM "$checksum_pid" 2>/dev/null
        wait "$checksum_pid" 2>/dev/null
    fi
    rm -rf -- "$checksum_dir"
}
trap cleanup EXIT
trap 'exit 130' HUP INT TERM
echo "Downloading from personal CANFAR storage with TRANSFER_JOBS=$TRANSFER_JOBS..."
download_status=0
queue_downloads || exit 1
checksum_python=$(resolve_checksum_python) || exit 1

pending=("$checksum_dir"/pending.*(N))
echo "Requesting fresh CANFAR SHA-256 for ${#pending[@]} selected files..."
"$checksum_python" "${0:A:h}/canfar_checksum_manifest.py" download-queue \
    "$checksum_dir" "$REMOTE_PRODUCT_ROOT" > "$checksum_dir/verified.queue" &
checksum_pid=$!
wait "$checksum_pid" || download_status=1
checksum_pid=
if [[ -s "$checksum_dir/verified.queue" ]]; then
    run_queue < "$checksum_dir/verified.queue" || download_status=1
fi

if (( download_status )); then
    echo "Download finished with errors." >&2
    exit 1
fi
echo "Download finished. All available selected files verified."
