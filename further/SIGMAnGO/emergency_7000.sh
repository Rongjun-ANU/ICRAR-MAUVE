#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage: bash emergency_7000.sh [--dry-run] [7000|7000_SFH16] [GALID ...]

Run from any directory in a CANFAR science session. Live runs require the
wrapper in /arc/home/RongjunHuang/ICRAR/further (the CANFAR home mount).
Inputs, results and logs use v3tk_v7.6.8_7000 under that directory.

By default, run Mass.sh, SFR.sh, and proxy_EWHa.sh for regular 7000, and
Mass.sh for 7000_SFH16. A run selector limits work to that variant. With
no galaxy IDs, discover uploaded folders. Use --dry-run to preview.

Examples:
  bash emergency_7000.sh --dry-run NGC4321
  bash emergency_7000.sh NGC4321
  bash emergency_7000.sh 7000_SFH16 NGC4321
USAGE
}

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
product_subdir=v3tk_v7.6.8_7000
product_dir="$script_dir/$product_subdir"
mode=both
dry_run=0
explicit=0
galaxies=()
seen=' '
is_galaxy() {
  [[ "$1" =~ ^(IC[0-9]+|NGC[0-9]+(_[0-9]+)?)$ ]]
}

while (( $# )); do
  case "$1" in
    -h|--help) usage; exit 0 ;;
    -n|--dry-run) dry_run=1 ;;
    7000|7000_SFH16)
      if [[ "$mode" != both ]]; then
        echo "ERROR: specify at most one run selector." >&2
        exit 2
      fi
      mode=$1
      ;;
    *)
      if ! is_galaxy "$1"; then
        echo "ERROR: invalid galaxy ID or option: $1" >&2
        exit 2
      fi
      if [[ "$seen" == *" $1 "* ]]; then
        echo "ERROR: duplicate galaxy ID: $1" >&2
        exit 2
      fi
      explicit=1
      galaxies+=("$1")
      seen+="$1 "
      ;;
  esac
  shift
done

if (( ! dry_run )) &&
   [[ ! "$script_dir" -ef /arc/home/RongjunHuang/ICRAR/further &&
      ! "$script_dir" -ef /home/RongjunHuang/ICRAR/further ]]; then
  echo "ERROR: live runs must use the wrapper in RongjunHuang's CANFAR ICRAR/further directory." >&2
  exit 1
fi
if [[ ! -d "$product_dir" || -L "$product_dir" ]]; then
  echo "ERROR: emergency product directory is missing: $product_dir" >&2
  exit 1
fi

if (( ! explicit )); then
  if [[ "$mode" == 7000_SFH16 ]]; then
    candidates=("$product_dir"/*_SFH16/)
  else
    candidates=("$product_dir"/*/)
  fi
  for dir in "${candidates[@]}"; do
    [[ -d "$dir" ]] || continue
    name=${dir%/}
    name=${name##*/}
    [[ "$mode" != 7000_SFH16 && "$mode" != both ]] || name=${name%_SFH16}
    if is_galaxy "$name" && [[ "$seen" != *" $name "* ]]; then
      galaxies+=("$name")
      seen+="$name "
    fi
  done
fi
if [[ -z "${galaxies[0]:-}" ]]; then
  echo "ERROR: no uploaded galaxies found for $mode in $product_dir" >&2
  exit 1
fi

find_fits() {
  local prefix=$1 suffix extension path
  shift
  for suffix in "$@"; do
    for extension in fits fits.gz; do
      path="${prefix}_${suffix}.${extension}"
      if [[ -s "$path" ]]; then
        printf '%s\n' "$path"
        return 0
      fi
    done
  done
  echo "ERROR: no nonempty FITS for $prefix ($*)" >&2
  return 1
}

run_sfh16_mass() (
  local galaxy=$1 run_id="${1}_SFH16" run_dir file binning sfh weights
  local stage view alias fresh target log publish=
  run_dir="$product_dir/$run_id"
  for file in CONFIG LOGFILE; do
    if [[ ! -s "$run_dir/$file" ]]; then
      echo "ERROR: missing or empty $run_dir/$file" >&2
      exit 1
    fi
  done
  binning=$(find_fits "$product_dir/$galaxy/$galaxy" spatial_binning_maps SPATIAL_BINNING_maps) || exit 1
  sfh=$(find_fits "$run_dir/$run_id" sfh_maps SFH_maps) || exit 1
  weights=$(find_fits "$run_dir/$run_id" sfh_weights sfh-weights) || exit 1

  stage=$(mktemp -d "${TMPDIR:-/tmp}/emergency_7000_SFH16.XXXXXX") || exit 1
  trap 'rm -rf -- "$stage"; if [[ -n "$publish" ]]; then rm -f -- "$publish"; fi' EXIT
  trap 'exit 130' INT
  trap 'exit 143' TERM
  view="$stage/$product_subdir/$galaxy"
  mkdir -p -- "$view" "$product_dir/mass_logs" || exit 1
  alias="$view/${run_id}_spatial_binning_maps.fits"
  [[ "$binning" != *.gz ]] || alias+=.gz
  # Mass.py names its output from the resolved binning basename.
  ln -L -- "$binning" "$alias" 2>/dev/null || cp -- "$binning" "$alias" || exit 1
  ln -s -- "$sfh" "$view/${sfh##*/}" || exit 1
  ln -s -- "$weights" "$view/${weights##*/}" || exit 1
  ln -s -- "$script_dir/Mass.py" "$stage/Mass.py" || exit 1
  log="$product_dir/mass_logs/${run_id}.log"
  # Run outside the regular tree so Mass.sh's cwd fallback cannot select its SFH inputs.
  cd "$stage" || exit 1
  if ! {
    printf 'Regular 7000 binning: %s\nSFH16 maps: %s\nSFH16 weights: %s\n' "$binning" "$sfh" "$weights"
    PRODUCT_PARENT="$stage" MASS_NGIST_CONFIG="$run_dir/CONFIG" bash "$script_dir/Mass.sh" 7000 "$galaxy"
  } >"$log" 2>&1; then
    echo "ERROR: $run_id Mass.sh failed. See $log" >&2
    exit 1
  fi

  fresh="$view/${run_id}_spatial_binning_maps_further.fits"
  target="$run_dir/${fresh##*/}"
  if [[ ! -s "$fresh" || -d "$target" ]]; then
    echo "ERROR: cannot publish $target. See $log" >&2
    exit 1
  fi
  publish=$(mktemp "$run_dir/.emergency_mass.XXXXXX") || exit 1
  cp -- "$fresh" "$publish" && mv -f -- "$publish" "$target" || exit 1
  publish=
  printf 'Saved %s\nMass log: %s\n' "$target" "$log"
)

sfr_work=
cleanup_sfr_work() {
  if [[ -n "$sfr_work" ]]; then rm -rf -- "$sfr_work"; fi
}
trap cleanup_sfr_work EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

run_sfr() {
  if [[ -z "$sfr_work" ]]; then
    sfr_work=$(mktemp -d "$product_dir/.emergency_sfr.XXXXXX") || return 1
    # SFR+Z.py writes its [S II] lookup files in its working directory.
    if ! ln -s -- "$script_dir/SFR+Z.py" "$sfr_work/SFR+Z.py" ||
       ! ln -s -- "$script_dir/MAUVE_Inclination.dat" "$sfr_work/MAUVE_Inclination.dat"; then
      cleanup_sfr_work
      sfr_work=
      return 1
    fi
  fi
  (cd "$sfr_work" && bash "$script_dir/SFR.sh" 7000 "$1")
}

cd "$script_dir"
export PRODUCT_PARENT="$script_dir"
export SHELL="$BASH"
export PYTHONDONTWRITEBYTECODE=1
failed=0
for galaxy in "${galaxies[@]}"; do
  regular_dir="$product_dir/$galaxy"
  sfh16_dir="$product_dir/${galaxy}_SFH16"
  if [[ -L "$regular_dir" || ( "$mode" != 7000 && -L "$sfh16_dir" ) ]]; then
    echo "ERROR: $galaxy emergency product folders must be real directories." >&2
    failed=1
    continue
  fi
  if [[ "$mode" != 7000_SFH16 && ( -d "$regular_dir" || "$mode" == 7000 || "$explicit" == 1 ) ]]; then
    if [[ ! -d "$regular_dir" ]]; then
      echo "ERROR: regular 7000 folder missing: $regular_dir" >&2
      failed=1
    else
      printf '7000 %s: Mass.sh -> SFR.sh -> proxy_EWHa.sh (%s)\n' "$galaxy" "$regular_dir"
      if (( ! dry_run )); then
        if MASS_NGIST_CONFIG= bash "$script_dir/Mass.sh" 7000 "$galaxy" && run_sfr "$galaxy"; then
          bash "$script_dir/proxy_EWHa.sh" 7000 "$galaxy" || failed=1
        else
          echo "ERROR: stopped the regular 7000 chain for $galaxy after a failed stage." >&2
          failed=1
        fi
      fi
    fi
  fi
  if [[ "$mode" != 7000 && ( -d "$sfh16_dir" || "$mode" == 7000_SFH16 || "$explicit" == 1 ) ]]; then
    if [[ ! -d "$sfh16_dir" ]]; then
      echo "ERROR: SFH16 folder missing: $sfh16_dir" >&2
      failed=1
    else
      printf '7000_SFH16 %s: Mass.sh only (%s)\n' "$galaxy" "$sfh16_dir"
      if (( ! dry_run )); then
        run_sfh16_mass "$galaxy" || failed=1
      fi
    fi
  fi
done
exit "$failed"
