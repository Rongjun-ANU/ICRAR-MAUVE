# Storage and runtime

P8 retained the shared images and current readers. The private report
`P8-20261215-v1` records the measurements on 15 December 2026.
No production change required a new [P7 comparison](validation.md).
The [scientific limits](known-limitations.md) still apply.

## Inherited gas maps at 7000 Å

Each row starts a fresh Python process on the same Mac. Times include
opening, reading and hashing uncompressed data. The second pass reopens the
file immediately. Only the application starts cold. The OS cache remained
uncontrolled, and the single-layer probe preceded the complete scan.
Wall time spans both passes after imports. RSS is the process high-water
mark. Neither reader wrote temporary data.

| Cube | File MB | Read | First s | Repeat s | Wall s | Peak RSS MB |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| IC3392 | 530.82 | Hα flux | 0.054 | 0.012 | 0.0666 | 55.0 |
| IC3392 | 530.82 | 370 layers | 0.458 | 0.317 | 0.775 | 73.1 |
| NGC4501 | 4121.57 | Hα flux | 0.046 | 0.019 | 0.065 | 63.4 |
| NGC4501 | 4121.57 | 370 layers | 2.689 | 2.617 | 5.306 | 75.8 |

All paired digests matched. NGC4501 lacks a matched local native gas run
and its inputs. The [64-bin JY22 pilot](validation.md#other-real-cases-and-gaps)
remains the bounded restart evidence for that galaxy. Separately, the
saved NGC4321 7000 Å native gas job took 10,712.69 s and peaked at
1,725.6 MB RSS during overlapping builds (`P72-NGC4321-20261215-v1`,
`timing.json`). These are different workloads.

## Native IC3392 storage trial

The reference is the 7000 Å gas file from `P525-IC3392-20261215-v1`.
Sizes include headers and padding. The archive above has different fields
and regional duplication. Only the following copies share the same native
values. The three files occupied 378,224,376 bytes together before filesystem
allocation overhead. Query times are medians of three opens in milliseconds
for O/H from JY22. Image queries had BINID in memory. The regional export
produces an SF image in memory. It includes 18,321 finite pixels.

| Layout | Bytes | BINID 977 ms | SF image ms | Decision |
| --- | ---: | ---: | ---: | --- |
| Shared images | 195698880 | 56.4 | 58.5 | Keep |
| MODEL_RESULTS | 176541120 | 61.7 | 72.3 | Defer D11 |
| Whole-file gzip level 6 | 5984376 | 264.2 | 371.4 | Reject for active reads, defer for archiving |

The table replaces only 14 float64 JY22 fields. Its header identifies the
run, gas file and spatial map by run ID and hashes. Each row holds one
BINID. A packed pixel mask per column follows column order after BINID.
The copy includes the bin grid. All 14 fields had constant values within
each supported bin and shared 91,418 pixels across 3,700 bins in this case.
The trial checks each support independently. Synthetic tests cover different
domains, missing pixels, signed zeros and infinities. All 258 original data
arrays matched byte for byte after reconstruction, including all untouched
flags and masks. Gzip restored the entire original file byte for byte.
The table saved 9.8% but needs a dedicated reader and lost the individual
image headers. Neither query improved in this small trial. No precision
change was tested. Timing differences from three reads are descriptive.

Keep using the existing [native readers](validation.md#native-notebook-comparisons)
and the original named HDUs for archive files. The experimental reader
only serves these disposable copies. The SF and bin probes do not validate
the full notebook suite against a new schema.

## Restart and worker limits

Defer D12. Six historical spatial pyqz bins from the saved P5.18 corrected
inputs matched all nine reference arrays exactly. Separate processes stopped
after three bins immediately before and after saving a prefix. The first
left no checkpoint. The second saved 6,819 bytes including the receipt.
Both resumes and the uninterrupted run agreed on IDs, values, flags,
failure records and final NumPy MT19937 state at seed 20260823 and 800 draws.
No real failure occurred. A synthetic failed row retained its ID, reason,
signed code and missing value. Tests rejected altered bytes and a wrong key.
Controlled exits do not establish resilience to a crash during a write.

The whole prefix depends on ordered and sorted IDs, row support, counts,
line order, fluxes, errors, initial state, verified grid and package bytes,
recipe, numerical sources, versions, architecture and thread settings.
Changing each of 19 top-level inputs separately changed the key. Downstream
FITS formatting is outside the trial. No cross-runtime reuse is supported.

The uninterrupted process took 5.00 s including startup. Resumes took
5.63 s with overlap and 4.31 s alone, excluding prefix creation. The two
processes overlapped for 5.63 s, used separate temporary directories and
left identical independent receipts. Peak recorded RSS was 268 MB.
Limit this trial to two processes, one numerical thread each, with at
least two physical cores and twice the measured full-process RSS available
per worker. The host reported ten physical cores and 2.78 GB available.
The checkpoint size excludes ephemeral model imports and filesystem
allocation. Keep one ordered stream per spatial run. Neither a speedup
nor safe parallel execution of full native builds follows from this sample.

## Reproduction

From the checkout on the pinned ICRAR environment, set `W` to the private
workspace and `T` to a new empty directory on the mounted temporary volume.
The saved report can be verified without regenerating any science products.

```bash
export PYTHONPATH=src PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export TMPDIR="$T" MPLCONFIGDIR="$T"
R="$W/work/P8-20261215-v1"
(cd "$R" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$R/code.sha256"
python -m pytest -q tests/integration/test_bin_tables.py tests/integration/test_resume.py
for c in IC3392 NGC4501; do
  for key in HA6562_FLUX ""; do
    python -m scripts.benchmark "../v3tk_v7.6.8_7000/$c/${c}_gas_bin_maps_further.fits" "$key"
  done
done
mkdir "$T/storage"
python -m scripts.storage_trial "$W" "$T/storage"
for f in image.fits table.fits image.fits.gz; do
  python -m scripts.benchmark "$T/storage/$f" ""
done
python -m scripts.check_resume "$W/work/P518-IC3392-20261214-v1" "$T/recheck"
```

The private files `reads.jsonl` and `native.jsonl` record raw scans.
The table scan reads stored HDUs without reconstruction. Use
`storage.json` for reconstruction and consumer timings, `verified.json`
for process intervals and `keys.json` for the input perturbations.
