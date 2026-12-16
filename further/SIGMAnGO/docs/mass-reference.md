# IC3392 mass references

The [stellar calculation guide](stellar.md) describes the native P5B
builder, its verification against these controls and the integrated table.

Use the three archived products for lossless storage checks. For a new
calculation in the pinned ICRAR environment, compare each branch with
its first rerun of the P0.1 snapshot after confirming the second run
reproduces it. Retain both identities. The regular 7000, regular 8900 and 7000 SFH16
fits have separate CONFIG files, SFH maps and weights. SFH16 shares the
original regular 7000 spatial binning. All three use the same observed cube.

## Repeat the comparison

Run from the checkout after checking the [input records](reference.md)
and the capacity of the mounted scratch volume. This runs the pinned
mass script six times, one process at a time. Keep the output,
including logs, private. Each trial copies the selected fit inputs to a
new directory. The unmodified driver writes there using one thread,
blocks of 16 rows and the `light_norm_to_r` interpretation.

```bash
conda activate ICRAR
. ./.env.local
python -B -m pytest -p no:cacheprovider -q tests/integration/test_mass_reference.py
scratch=/Volumes/Toshiba1TB/Codex/tmp/SIGMAnGO
work=$(mktemp -d "$scratch/P07-mass-XXXXXXXX")
TMPDIR="$work" PYTHONNOUSERSITE=1 python -B -u -m scripts.check_mass_reference \
    --workspace "$SIGMANGO_WORKSPACE" --inventory IC3392-20261214-v1 \
    --snapshot 20261214-v1 --output "$work/check"
```

The cube can require several GiB of memory when read from gzip.
Use `--cube-copy PATH` to reuse a local copy across the trials when
external reads are slow. The filename and SHA-256 must match the original.
Keep the copy in a dedicated directory without an uncompressed counterpart.

## Read the evidence

Each branch JSON records the original and rerun file hashes, five input
hashes and two comparisons. The combined `mass-reference.json` includes
the snapshot, inventory and package versions. A successful exit means
the two fresh runs agreed on all populated arrays, coverage and header
values except the trial CONFIG path. Compare `archive_vs_fresh` separately.
Every image must contain finite samples to pass. Check signed zeros, NaN
positions, infinity signs, data types, units, pixel order and the original
WCS cards. The checker also reports raw image byte equality.

The regular archived source matches Git blob
`15c31e6f0e6ab13ee5b05cf5cbdc7af0b23ac353` in the parent ICRAR
repository. The frozen driver replaces the pPXF call for fixed-velocity
template rebinning and changes cube discovery for PHANGS. IC3392 uses the
MAUVE cube. The two regular preparation functions returned identical
normalisation means for all 477 templates in each wavelength range in
the local environment. The archived SFH16 driver has a separate digest
that we could not match in the available `Mass.py` history.

The archives record Astropy 7.1.0. The reruns used 7.0.2. To localise
any drift, `mass-replay.json` compares the last arithmetic steps using
the archived corrected magnitudes, their errors, the stored mass-to-light
ratio and the binning WCS. It uses the original 16.5 Mpc distance,
Bessell R solar magnitude of 4.61, inclination table and intrinsic
thickness of 0.2. It counts consecutive float64 values between the replay
and each stored value. These counts describe the observed differences.
They do not set a tolerance for future comparisons or identify a specific
library as the cause.

## IC3392 result with snapshot `20261214-v1`

The two independent reruns of each branch reproduced every image byte
for byte. Their file hashes differ because the CONFIG path records the
trial directory. Each archive agreed with its rerun on all image coverage,
units and WCS cards. The six inherited images, four magnitude images,
`ML_R` and `LOGMSTAR_ERR` matched exactly. Five derived images differed
in the last digits of their stored values. Replaying the final arithmetic
from the archived inputs reproduced all five rerun images exactly. The
table gives the largest observed number of float64 steps from the archive
across the three branches.

| Field | Unit of the residual | Maximum steps |
| --- | --- | ---: |
| `FLUX_R_corr` | nanomaggies | 1 |
| `FLUX_R_corr_ERR` | nanomaggies | 2 |
| `LOGMSTAR` | dex in solar masses | 1 |
| `LOGMASS_SURFACE_DENSITY` | dex in solar masses per square kiloparsec | 1 |
| `LOGMASS_SURFACE_DENSITY_ERR` | dex | 4 |
