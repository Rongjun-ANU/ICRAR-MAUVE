#!/usr/bin/env bash
# Mass.sh – run Mass.py sequentially for a list of MAUVE galaxies
# --------------------------------------------------------------
# Usage examples:
#   ./Mass.sh                 # default galaxy list below
#   ./Mass.sh NGC4064 NGC4192 # custom list
#   ./Mass.sh NGC4254         # one PHANGS-native MAUVE galaxy
#   ./Mass.sh normal NGC4321  # one galaxy from the normal run
#   ./Mass.sh 7000 NGC4321    # one galaxy from the 7000 run
#   ./Mass.sh 7000_SFH16 NGC4321  # use the SFH16 fit and original 7000 binning
#   ./Mass.sh 7000_SFH16 --dry-run   # preview a full SFH16 rerun
# --------------------------------------------------------------
# Changes (2026-06-13):
#   - PHANGS_CUBE_ROOT can point NGC4254/NGC4321/NGC4535 at a separate
#     PHANGS-native datacube storage directory.
#   - PHANGS-native VOS cubes are staged temporarily with vcp when no local
#     copy exists, then removed after the Mass.py run. The default staging
#     root is /scratch.
#
# Changes (2026-06-29):
#   - Product runs are resolved from /arc/projects/mauve/products first, then
#     ./projects/mauve/products, then the current working directory.
#   - Supports normal/7000 run selectors and writes logs under the selected
#     v3tk_v7.6.8 or v3tk_v7.6.8_7000 product folder.
#   - Auto-discovery only queues IC/NGC galaxy folders that contain stellar
#     population inputs for the selected run.
#
# Changes (2026-07-26):
#   - Validate every queued galaxy ID, including explicit command-line targets,
#     so product-side *_logs directories cannot be treated as galaxies.
#
# Changes (2026-08-01):
#   - Document the existing RUN GALAXY form for selecting one galaxy from one
#     run, e.g. `normal NGC4321` or `7000 NGC4321`.
#
# Changes (2026-10-08):
#   - Print a final list of failed galaxies with run, exit code, and log path.
# Changes (2026-10-29):
#   - Mass LIGHT-to-R now reconstructs nGIST's prepared SSP mean rather than
#     the former raw-window approximation; CONFIG/LSFs are required and errors
#     no longer trigger an automatic V-band approximation. Forward explicit
#     library, CONFIG, LSF and coefficient-convention overrides below.
# Changes (2026-10-30):
#   - Read VELSCALE from run CONFIG; intermediate HDF5 spectra and h5py are
#     not required for Mass post-processing of the final CANFAR products.
# Changes (2026-11-12):
#   - Use the fixed PHANGS cube in the v3tk cube directory first. Keep
#     the original local lookup and PHANGS VOS-to-scratch staging as fallbacks.
# Changes (2026-12-12):
#   - Add an explicit 7000_SFH16 mass-only run. Logs go alongside the ordinary
#     7000 logs as mass_logs/GALID_SFH16.log. No selector still runs normal and 7000.

set -euo pipefail

DRY_RUN=0
if [[ "${1:-}" == --dry-run ]]; then DRY_RUN=1; shift; fi
if [[ "${2:-}" == --dry-run ]]; then DRY_RUN=1; set -- "$1" "${@:3}"; fi

# ──────────────────────────────────────────────────────────────
# 1.  User-configurable variables
# ──────────────────────────────────────────────────────────────
ROOT_LOCAL="$PWD"                        # Local fallback root
CUBE_ROOT="${CUBE_ROOT:-/arc/projects/mauve/cubes/v3tk}"
PHANGS_CUBE_ROOT="${PHANGS_CUBE_ROOT:-}"
PHANGS_NATIVE_VOS_DIR="vos:phangs/RELEASES/PHANGS-MUSE/DR1.0/DATACUBES"
PHANGS_STAGING_ROOT="${PHANGS_STAGING_ROOT:-/scratch}"
SCRIPT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/Mass.py"
LOG_PREFIX="mass"               # Per-run logs live under ${PRODUCT_SUBDIR}/${LOG_PREFIX}_logs

EXTRA_ARGS=()
if [[ -n "${MASS_TEMPLATE_LIBRARY_DIR:-}" ]]; then
  EXTRA_ARGS+=(--template-library-dir "$MASS_TEMPLATE_LIBRARY_DIR")
fi
if [[ -n "${MASS_NGIST_CONFIG:-}" && "${1:-}" != 7000_SFH16 ]]; then
  EXTRA_ARGS+=(--ngist-config "$MASS_NGIST_CONFIG")
fi
if [[ -n "${MASS_LSF_DIR:-}" ]]; then
  EXTRA_ARGS+=(--lsf-dir "$MASS_LSF_DIR")
fi
if [[ -n "${MASS_SFH_WEIGHT_INTERPRETATION:-}" ]]; then
  EXTRA_ARGS+=(--sfh-weight-interpretation "$MASS_SFH_WEIGHT_INTERPRETATION")
fi
if [[ "${MASS_DISABLE_STAT:-0}" == "1" ]]; then
  EXTRA_ARGS+=(--disable-stat-propagation)
fi

if [[ -z "${MASS_NCPUS:-}" ]]; then
  if command -v nproc >/dev/null 2>&1; then
    MASS_NCPUS="$(nproc)"
  elif command -v getconf >/dev/null 2>&1; then
    MASS_NCPUS="$(getconf _NPROCESSORS_ONLN)"
  else
    MASS_NCPUS="0"
  fi
fi
if [[ "${MASS_NCPUS}" =~ ^[0-9]+$ ]] && (( MASS_NCPUS > 0 )); then
  EXTRA_ARGS+=(--ncpus "$MASS_NCPUS")
fi

if [[ -n "${MASS_ROW_BLOCK_SIZE:-}" ]]; then
  EXTRA_ARGS+=(--row-block-size "$MASS_ROW_BLOCK_SIZE")
fi

if [[ -n "${PYTHON_BIN:-}" ]]; then
  PYTHON_BIN="$(command -v "$PYTHON_BIN" 2>/dev/null || printf '%s' "$PYTHON_BIN")"
elif [[ -n "${CONDA_PREFIX:-}" && -x "${CONDA_PREFIX}/bin/python" ]]; then
  PYTHON_BIN="${CONDA_PREFIX}/bin/python"
elif command -v python >/dev/null 2>&1; then
  PYTHON_BIN="$(command -v python)"
elif command -v python3 >/dev/null 2>&1; then
  PYTHON_BIN="$(command -v python3)"
else
  echo "ERROR: could not find a usable Python executable." >&2
  exit 1
fi

if (( ! DRY_RUN )) && ! "$PYTHON_BIN" -c 'import numpy, astropy, scipy, matplotlib, speclite, ppxf, yaml' >/dev/null 2>&1; then
  echo "ERROR: $PYTHON_BIN is missing one or more required Python packages for Mass.py." >&2
  echo "       Activate the science environment or set PYTHON_BIN to the correct interpreter." >&2
  exit 1
fi

discover_product_parent() {
  local candidates=(
    "${PRODUCT_PARENT:-}"
    "/arc/projects/mauve/products"
    "$PWD/projects/mauve/products"
    "$PWD"
  )
  local candidate
  for candidate in "${candidates[@]}"; do
    [[ -n "$candidate" && -d "$candidate" ]] && { printf '%s\n' "$candidate"; return; }
  done
  printf '%s\n' "$PWD"
}

run_subdir() {
  case "$1" in
    normal) printf '%s\n' "v3tk_v7.6.8" ;;
    7000|7000_SFH16) printf '%s\n' "v3tk_v7.6.8_7000" ;;
  esac
}

is_run_selector() {
  case "$1" in
    normal|7000|7000_SFH16) return 0 ;;
    *) return 1 ;;
  esac
}

is_galaxy_dir_name() {
  [[ "$1" =~ ^(IC[0-9]+|NGC[0-9]+(_[0-9]+)?)$ ]]
}

has_mass_inputs() {
  local gal_dir="$1"
  local gal="$2"
  local bin_ok=1 sfh_ok=1 weights_ok=1
  [[ -f "$gal_dir/${gal}_SPATIAL_BINNING_maps.fits" || -f "$gal_dir/${gal}_SPATIAL_BINNING_maps.fits.gz" || \
     -f "$gal_dir/${gal}_spatial_binning_maps.fits" || -f "$gal_dir/${gal}_spatial_binning_maps.fits.gz" ]] && bin_ok=0
  [[ -f "$gal_dir/${gal}_SFH_maps.fits" || -f "$gal_dir/${gal}_SFH_maps.fits.gz" || \
     -f "$gal_dir/${gal}_sfh_maps.fits" || -f "$gal_dir/${gal}_sfh_maps.fits.gz" ]] && sfh_ok=0
  [[ -f "$gal_dir/${gal}_sfh-weights.fits" || -f "$gal_dir/${gal}_sfh-weights.fits.gz" || \
     -f "$gal_dir/${gal}_sfh_weights.fits" || -f "$gal_dir/${gal}_sfh_weights.fits.gz" ]] && weights_ok=0
  (( bin_ok == 0 && sfh_ok == 0 && weights_ok == 0 ))
}

run_root_for_subdir() {
  local subdir="$1"
  if [[ -d "$PRODUCT_PARENT/$subdir" ]]; then
    printf '%s\n' "$PRODUCT_PARENT"
  elif [[ -d "$PWD/$subdir" ]]; then
    printf '%s\n' "$PWD"
  else
    printf '%s\n' "$PRODUCT_PARENT"
  fi
}

discover_galaxies_for_run() {
  local run_root="$1"
  local subdir="$2"
  local label="$3"
  local run_dir="$run_root/$subdir"
  local dir gal
  [[ -d "$run_dir" ]] || return 0
  for dir in "$run_dir"/*; do
    [[ -d "$dir" ]] || continue
    gal="$(basename "$dir")"
    if [[ "$label" == 7000_SFH16 ]]; then
      [[ "$gal" == *_SFH16 ]] || continue
      gal="${gal%_SFH16}"
      is_galaxy_dir_name "$gal" && printf '%s\n' "$gal"
      continue
    fi
    is_galaxy_dir_name "$gal" && has_mass_inputs "$dir" "$gal" && printf '%s\n' "$gal"
  done | sort
}

PRODUCT_PARENT="$(cd "$(discover_product_parent)" && pwd -P)"
# Invocation forms: no args = both runs/all discovered galaxies; RUN = one
# run/all discovered galaxies; GALAXY = both runs/that galaxy; RUN GALAXY = one
# run/that galaxy. Multiple galaxy arguments are also accepted.
RUN_LABELS=(normal 7000)
GALAXY_ARGS=()
if [[ $# -gt 0 ]]; then
  if is_run_selector "$1"; then
    RUN_LABELS=("$1")
    shift
    GALAXY_ARGS=("$@")
  else
    GALAXY_ARGS=("$@")
  fi
fi

TASKS=()
for RUN_LABEL in "${RUN_LABELS[@]}"; do
  PRODUCT_SUBDIR="$(run_subdir "$RUN_LABEL")"
  RUN_ROOT="$(run_root_for_subdir "$PRODUCT_SUBDIR")"
  if [[ ${#GALAXY_ARGS[@]} -gt 0 ]]; then
    GALAXIES=("${GALAXY_ARGS[@]}")
  else
    GALAXIES=()
    while IFS= read -r GAL; do GALAXIES+=("$GAL"); done < <(
      discover_galaxies_for_run "$RUN_ROOT" "$PRODUCT_SUBDIR" "$RUN_LABEL"
    )
  fi
  for GAL in ${GALAXIES[@]+"${GALAXIES[@]}"}; do
    if [[ "$RUN_LABEL" == 7000_SFH16 ]]; then GAL="${GAL%_SFH16}"; fi
    if ! is_galaxy_dir_name "$GAL"; then
      printf 'ERROR: invalid galaxy ID %q; expected IC<digits>, NGC<digits>, or NGC<digits>_<digits>.\n' "$GAL" >&2
      exit 2
    fi
    task="${RUN_LABEL}|${RUN_ROOT}|${PRODUCT_SUBDIR}|${GAL}"
    for queued in ${TASKS[@]+"${TASKS[@]}"}; do
      [[ "$task" != "$queued" ]] || continue 2
    done
    TASKS+=("$task")
  done
done

if [[ "${RUN_LABELS[0]}" == 7000_SFH16 && ${#TASKS[@]} -eq 0 ]]; then
  echo "ERROR: no SFH16 folders in $RUN_ROOT/$PRODUCT_SUBDIR" >&2
  exit 1
fi

# Mass.py matches a shared filename keyword across all three inputs. Only the
# binning map is inherited. Keep the temporary SFH16 name after path resolution.
find_sfh16_input() {
  local dir="$1" prefix="$2" suffix ext path
  shift 2
  for suffix in "$@"; do
    for ext in fits fits.gz; do
      path="$dir/${prefix}_${suffix}.$ext"
      if [[ -s "$path" ]]; then printf '%s\n' "$path"; return 0; fi
    done
  done
  echo "ERROR: missing $prefix $* under $dir" >&2
  return 1
}

SFH_VIEW=""
cleanup_sfh16() {
  if [[ -n "$SFH_VIEW" ]]; then
    rm -rf -- "$SFH_VIEW"
    SFH_VIEW=""
  fi
}
trap cleanup_sfh16 EXIT
trap 'exit 130' INT TERM HUP

prepare_sfh16() {
  local products="$RUN_ROOT/$PRODUCT_SUBDIR" bin maps weights alias_path
  local dir="$products/$RUN_ID"
  if [[ ! -s "$dir/CONFIG" || ! -s "$dir/LOGFILE" ]]; then
    echo "ERROR: missing CONFIG or LOGFILE in $dir" >&2
    return 1
  fi
  if [[ -n "${MASS_NGIST_CONFIG:-}" && ! "$MASS_NGIST_CONFIG" -ef "$dir/CONFIG" ]]; then
    echo "ERROR: use this SFH16 run's CONFIG: $dir/CONFIG" >&2
    return 1
  fi
  bin=$(find_sfh16_input "$products/$GAL" "$GAL" spatial_binning_maps SPATIAL_BINNING_maps) || return 1
  maps=$(find_sfh16_input "$dir" "$RUN_ID" sfh_maps SFH_maps) || return 1
  weights=$(find_sfh16_input "$dir" "$RUN_ID" sfh_weights sfh-weights) || return 1
  printf 'SFH16 source: %s\nOriginal 7000 binning: %s\nSFH maps: %s\nSFH weights: %s\n' "$dir" "$bin" "$maps" "$weights"
  SFH_VIEW=$(mktemp -d "${TMPDIR:-/tmp}/mass_SFH16.XXXXXXXX") || return 1
  mkdir "$SFH_VIEW/$GAL" || return 1
  alias_path="$SFH_VIEW/$GAL/${RUN_ID}_spatial_binning_maps.fits"
  [[ "$bin" != *.gz ]] || alias_path+=.gz
  ln -L "$bin" "$alias_path" 2>/dev/null || cp "$bin" "$alias_path" || return 1
  ln -s "$maps" "$SFH_VIEW/$GAL/${RUN_ID}_sfh_maps.fits" || return 1
  ln -s "$weights" "$SFH_VIEW/$GAL/${RUN_ID}_sfh_weights.fits" || return 1
  INPUT_ARGS=(--root "$SFH_VIEW" --product-subdir . --fallback-root "$SFH_VIEW" --ngist-config "$dir/CONFIG")
}

publish_sfh16() {
  local name="${RUN_ID}_spatial_binning_maps_further.fits"
  local result="$SFH_VIEW/$GAL/$name" dir="$RUN_ROOT/$PRODUCT_SUBDIR/$RUN_ID" staged
  [[ -s "$result" ]] || { echo "ERROR: Mass.py did not produce $result" >&2; return 1; }
  staged=$(mktemp "$dir/.mass_output.XXXXXXXX") || return 1
  if ! cp -p "$result" "$staged" || ! mv -f "$staged" "$dir/$name"; then
    rm -f -- "$staged"
    return 1
  fi
  echo "Installed SFH16 mass map: $dir/$name"
}

is_phangs_native_galid() {
  case "$1" in
    NGC4254|NGC4321|NGC4535) return 0 ;;
    *) return 1 ;;
  esac
}

phangs_native_filename() {
  printf '%s_PHANGS_DATACUBE_native.fits\n' "$1"
}

# ──────────────────────────────────────────────────────────────
# 2.  Main loop
# ──────────────────────────────────────────────────────────────
all_start=$(date +%s)
run_status=0
FAILED_TASKS=()

for TASK in ${TASKS[@]+"${TASKS[@]}"}; do
  IFS='|' read -r RUN_LABEL RUN_ROOT PRODUCT_SUBDIR GAL <<<"$TASK"
  RUN_ID="$GAL"
  if [[ "$RUN_LABEL" == 7000_SFH16 ]]; then RUN_ID="${GAL}_SFH16"; fi
  LOGDIR="$RUN_ROOT/$PRODUCT_SUBDIR/${LOG_PREFIX}_logs"
  LOGFILE="$LOGDIR/${RUN_ID}.log"
  if (( DRY_RUN )); then
    echo "PLAN $RUN_LABEL / $GAL -> $RUN_ROOT/$PRODUCT_SUBDIR/$RUN_ID/${RUN_ID}_spatial_binning_maps_further.fits | $LOGFILE"
    continue
  fi
  mkdir -p "$LOGDIR"
  if [[ "$RUN_LABEL" == 7000_SFH16 ]]; then
    # A failed or running fit must not look like a completed backup input.
    LOGFILE="$LOGDIR/${RUN_ID}.running.log"
  fi
  printf "\n====================  %s / %s  ====================\n" "$RUN_LABEL" "$GAL"
  INPUT_ARGS=(--root "$RUN_ROOT" --product-subdir "$PRODUCT_SUBDIR" --fallback-root "$ROOT_LOCAL")
  PHANGS_ARGS=()
  STAGED_PHANGS_CUBE=""
  status=0

  start=$(date +%s)
  set +e
  {
    echo "Python executable: $PYTHON_BIN"
    "$PYTHON_BIN" --version
    echo "PYTHONUNBUFFERED: 1"
    echo "Product root     : $RUN_ROOT"
    echo "Product subdir   : $PRODUCT_SUBDIR"
    echo "Cube root        : $CUBE_ROOT"
    echo "PHANGS cube root : ${PHANGS_CUBE_ROOT:-<none>}"
    echo "PHANGS VOS dir   : $PHANGS_NATIVE_VOS_DIR"
    echo "PHANGS stage root: $PHANGS_STAGING_ROOT"
    echo "Local fallback   : $ROOT_LOCAL"
    echo "MASS_DISABLE_STAT: ${MASS_DISABLE_STAT:-0}"
    echo "MASS_NCPUS       : ${MASS_NCPUS}"
    echo "MASS_ROW_BLOCK_SIZE: ${MASS_ROW_BLOCK_SIZE:-default}"
    echo "SSP library     : ${MASS_TEMPLATE_LIBRARY_DIR:-automatic}"
    echo "nGIST CONFIG    : ${MASS_NGIST_CONFIG:-beside selected weights}"
    echo "LSF directory   : ${MASS_LSF_DIR:-run resources then script directory}"
    echo "Weight convention: ${MASS_SFH_WEIGHT_INTERPRETATION:-light_norm_to_r}"
    echo
  } >"$LOGFILE" 2>&1

  if [[ "$RUN_LABEL" == 7000_SFH16 ]]; then
    prepare_sfh16 >>"$LOGFILE" 2>&1
    status=$?
  fi
  if [[ $status -eq 0 ]] && is_phangs_native_galid "$GAL"; then
    PHANGS_FILE="$(phangs_native_filename "$GAL")"
    FIXED_PHANGS_CUBE="$CUBE_ROOT/${PHANGS_FILE%.fits}_fixed.fits"
    if [[ -f "$FIXED_PHANGS_CUBE.gz" || -f "$FIXED_PHANGS_CUBE" ]]; then
      echo "Using fixed PHANGS cube from $CUBE_ROOT" | tee -a "$LOGFILE"
    elif [[ -n "$PHANGS_CUBE_ROOT" && -f "$PHANGS_CUBE_ROOT/$PHANGS_FILE" ]]; then
      PHANGS_ARGS+=(--phangs-cube-root "$PHANGS_CUBE_ROOT")
    elif [[ -f "$CUBE_ROOT/$PHANGS_FILE" ]]; then
      PHANGS_ARGS+=(--phangs-cube-root "$CUBE_ROOT")
    else
      if ! command -v vcp >/dev/null 2>&1; then
        echo "ERROR: no local PHANGS cube found for $GAL and vcp is not available." | tee -a "$LOGFILE" >&2
        status=1
      else
        STAGE_DIR="${PHANGS_STAGING_ROOT%/}"
        STAGED_PHANGS_CUBE="$STAGE_DIR/$PHANGS_FILE"
        mkdir -p "$STAGE_DIR"
        echo "Staging PHANGS cube: $PHANGS_NATIVE_VOS_DIR/$PHANGS_FILE -> $STAGED_PHANGS_CUBE" | tee -a "$LOGFILE"
        vcp "$PHANGS_NATIVE_VOS_DIR/$PHANGS_FILE" "$STAGED_PHANGS_CUBE" 2>&1 | tee -a "$LOGFILE"
        stage_status=${PIPESTATUS[0]}
        if [[ $stage_status -eq 0 ]]; then
          PHANGS_ARGS+=(--phangs-cube-root "$STAGE_DIR")
        else
          status=$stage_status
        fi
      fi
    fi
  fi

  if [[ $status -eq 0 ]]; then
    PYTHONUNBUFFERED=1 "$PYTHON_BIN" -u "$SCRIPT" \
      -g "$GAL" \
      "${INPUT_ARGS[@]}" \
      --cube-root "$CUBE_ROOT" \
      ${PHANGS_ARGS[@]+"${PHANGS_ARGS[@]}"} \
      ${EXTRA_ARGS[@]+"${EXTRA_ARGS[@]}"} \
      2>&1 | tee -a "$LOGFILE"
    status=$?  # pipefail includes a failed log write
  fi
  if [[ "$RUN_LABEL" == 7000_SFH16 && $status -eq 0 ]]; then
    publish_sfh16 >>"$LOGFILE" 2>&1
    status=$?
  fi
  cleanup_sfh16

  if [[ -n "$STAGED_PHANGS_CUBE" ]]; then
    rm -f "$STAGED_PHANGS_CUBE"
  fi
  set -e
  end=$(date +%s)
  dur=$((end - start))
  mins=$((dur / 60)); secs=$((dur % 60))

  if [[ "$RUN_LABEL" == 7000_SFH16 && $status -ne 0 ]]; then
    mv -f "$LOGFILE" "$LOGDIR/${RUN_ID}.failed.log"
    LOGFILE="$LOGDIR/${RUN_ID}.failed.log"
  fi
  if [[ $status -eq 0 ]]; then
    msg="✅  $RUN_LABEL / $GAL finished in ${mins}m${secs}s"
  else
    run_status=1
    FAILED_TASKS+=("  - $RUN_LABEL / $GAL (exit $status) - see $LOGFILE")
    msg="🛑  $RUN_LABEL / $GAL failed (exit $status) after ${mins}m${secs}s – see $LOGFILE"
  fi
  echo "$msg" | tee -a "$LOGFILE"      # append to log + echo to screen
  if [[ "$RUN_LABEL" == 7000_SFH16 && $status -eq 0 ]]; then
    mv -f "$LOGFILE" "$LOGDIR/${RUN_ID}.log"
  fi
done

all_end=$(date +%s)
tot=$((all_end - all_start))
printf "Using Python executable: %s\n" "$PYTHON_BIN"
if [[ $run_status -eq 0 ]]; then
  printf "\n🏁  Mass.sh completed in %dh%02dm%02ds\n" \
       $((tot/3600)) $(((tot/60)%60)) $((tot%60))
else
  printf "\n🛑  Mass.sh completed with one or more failures in %dh%02dm%02ds\n" \
       $((tot/3600)) $(((tot/60)%60)) $((tot%60)) >&2
  printf 'Failed tasks (%d):\n' "${#FAILED_TASKS[@]}" >&2
  printf '%s\n' "${FAILED_TASKS[@]}" >&2
fi

exit "$run_status"
