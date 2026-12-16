# Reading the IC3392 development products

The private build `P4-IC3392-20261214-v1` contains seven FITS files. The
`ARCHIVE-1` profile preserves existing values. The primary header records
the run, build, family, number of leading quality images and provenance
digest. The gas header also gives the wavelength limits, number of omitted
physical fields and skipped methods. Keep the manifest with the files.

## Which properties are available?

The [coverage rules](../src/sigmango/coverage.py) take the intersection of
the GAS interval in each run's CONFIG and complete native gas BIN flux and
error images. The decision uses the line identities and adopted wavelengths
of the original driver. It never uses an archived derived image as evidence
that a line was observed. All six core BPT pairs are required for this
two-diagram archive profile. A missing optional pair disables only the
methods that require it. Keep all available individual lines, including
[S III] λ6312.

| Method | Required measurements beyond Hα, Hβ and the [S II] pair | 7000 | 8900 |
| --- | --- | --- | --- |
| [N II] temperature and K25 | `NII5754`, `NII6548`, `NII6583` | Available | Available |
| [N II] + [O II] λ7325 | [N II] temperature inputs, `OII7318`, `OII7319`, `OII7329`, `OII7330`, `OIII4958`, `OIII5006` | Skipped | Available |
| Measured [S III] temperature | `SIII6312` and `SIII9068` (λ9069) | Skipped | Skipped |
| Direct BR24 oxygen abundance | [N II], both oxygen groups and measured [S III] temperature inputs | Skipped | Skipped |

Each skipped group loses its dependent estimates, uncertainties, flags and
regional aliases together. `TE_OIII_NII_CHAIN` belongs to the λ7325 pathway.
The [N II] chain infers its intermediate [S III] temperature and can run
without observed λ9069. Missing observations differ from weak lines or a
failed fit. A covered method remains in the file even when its historical
selection contains no finite estimates.

The 7000 and 8900 gas products have 186 and 223 HDUs including their
primaries. Their leading sections contain 91 and 112 quality images.
The [physical index](../schemas/development_hdus.csv) gives the names and
units. The [historical dictionary](data-dictionary.md) includes all the
old placeholders for comparison. Use names for access, since indices vary.

## Open a build

Use the ICRAR environment from the repository root. Source your local
workspace settings first. Use a new ID with the builder to repeat a run.
It reserves a fresh directory and publishes the completion manifest last.

```bash
. ./.env.local
export PYTHONPATH=src
export SIGMANGO_BUILD=P4-IC3392-20261214-v1
# To reproduce into a separate new directory
python -B -m scripts.build_products --workspace "$SIGMANGO_WORKSPACE" \
    --inventory IC3392-20261214-v1 --build my-fresh-archive
```

The example below reads the existing build selected by `SIGMANGO_BUILD`.
You can also pass `workspace=` and `build=` explicitly. The loader checks
the manifest, file hashes, identity and schema before returning an image.

```python
from sigmango import Galaxy

g = Galaxy("IC3392", band=7000)
mass = g.stellar["LOGMSTAR"]
d16 = g.gas["O_H_D16"]
error = g.gas["O_H_COMBINED_C20_ERR"]
hii = g.mask["HII"]
flag = g.flag["PYQZ_FLAG"]
ew = g.ewha["PROXY_EWHA"]
counts = g.bin_table
print(g.provenance["inventory"], g.coverage.describe()["methods"])
print(g.skipped["O_H_BR24_DIRECT"])

refit = Galaxy("IC3392", band=7000, stellar_variant="SFH16")
red = Galaxy("IC3392", band=8900)
assert "O_H_NII_OII7325" in red.gas and "O_H_NII_OII7325" not in g.gas
```

- The SFH16 selection changes the stellar file only. It shares the regular
  7000 gas, EW and spatial bins. There is no 8900 SFH16 variant.
- Image names are case insensitive. The reader returns read-only arrays.
  A missing method raises `UnavailableMethodError`, a `KeyError` with its
  missing lines. Use membership tests when iterating over runs.
- `g.legacy("PYQZ_FLAG_SF")` applies SF to the one signed flag with −99
  outside. `g.legacy("HALPHA_SFR_CORR_HII")` selects `SIGMA_SFR` (per kpc²).
  The unsuffixed legacy name maps to `SFR_HA` (per pixel). Use the
  registered names in the historical dictionary, including the original
  order of uncertainty and region tokens. Pass `family="stellar"` or
  `family="ewha"` for those source names.
- `g.bins` reads native spatial `BINID`. The bin table counts pixels per
  nonnegative spatial ID, retaining zero. `g.legacy("BIN_ID")` reads the
  gas file's own map. The manifest locates each distinct upstream file and
  records its digest. Upstream references, bin tables and regional exports
  require access to those files.
- Use `Galaxy.from_directory(directory, "IC3392", band=8900)` to read an
  offline copy of a completed build, including its manifest and relative
  product tree. Stored maps and regional views work without the original
  workspace. Pass `workspace=` to enable the upstream references.

## Export an image subset

```python
from pathlib import Path
from tempfile import TemporaryDirectory

with TemporaryDirectory() as scratch:
    path = g.export(Path(scratch) / "IC3392_HII.fits", region="HII",
                    fields=["O_H_COMBINED_C20", "O_H_COMBINED_C20_ERR", "PYQZ_FLAG", "SFR_HA"])
    print(path)
```

For a persistent copy, pass an unused path in your private output directory.
Open `IC3392_HII.fits[O_H_COMBINED_C20]` in DS9 and turn on the celestial
grid. The file contains the full original footprint. HDUs 1 and 2 hold
the region mask and spatial bin IDs. The other HDUs follow the request
order. A floating field has NaN outside the region. Integer codes preserve
their registered fills. Use the region image to distinguish an exterior
fill from a selected value. Exports retain geometric WCS and units and
omit internal processing history.

Exports require a common celestial transform. For IC3392 the archived EW
primary declares ICRS, while the continuum fields and the HII mask use
FK5. The reader preserves these headers separately and rejects combining
the two frames. It ignores optional astrometric uncertainty cards only
when comparing the transforms.

## Verification and limits

```bash
SIGMANGO_REGRESSION_ROOT="$SIGMANGO_WORKSPACE" SIGMANGO_P4_BUILD="$SIGMANGO_BUILD" \
    python -B -m pytest -p no:cacheprovider -q -rs tests
python -B -m scripts.check_direct --workspace "$SIGMANGO_WORKSPACE" --build "$SIGMANGO_BUILD"
```

The archive round trip checks every retained field, including the 203
regional views at 7000 and 237 at 8900. For an old HII and SF pair, the
reader can only recover the archived union. The writer validates overlap
and fill codes and records `SIGMCOV=HII_OR_SF`. Values outside that union
remain unknown unless an unselected source exists.

The [temperature check](../scripts/check_direct.py) separately runs the
[new solvers](../src/sigmango/metallicity/direct_method.py) on archived
corrected lines and measured [S II] density, using the original raw
measurements for the detection gates. It leaves the archive build intact.
This replay retains the original red [O II] integer labels. The
[native calculation](plasma.md) uses four distinct transitions and
records the difference separately.
The calculation uses all numerically usable inputs independently of HII
and SF. Apply the appropriate detection and calibration flags before
scientific use. In particular, K25 requires a valid [N II] temperature
between 8000 and 13000 K inclusive. A numerical extrapolation outside
this range is excluded by `NII_K25_VALID`.

The check reports exact comparisons separately for the original expressions
on the current runtime and the archived selected maps. A difference in
either comparison produces a nonzero exit status. All-empty maps provide
no test of the finite calculation.

For `P4-IC3392-20261214-v1`, both selections of every supported temperature,
ionic abundance and related flag or error agree with the frozen expressions
on the same runtime. The stricter archive comparison reports differences
in 12 of the 28 regional images at 8900. All 10 at 7000 agree. The pixel
support and flags match at both wavelengths. The maximum difference in
12 + log(O/H) from the λ7325 method is 8.88 × 10⁻¹⁶ dex and in its
uncertainty is 2.82 × 10⁻⁶ dex. The larger O⁺ residuals are consistent
with an alternate interpolation diagonal in the Hβ emissivity table.
This check does not establish which runtime produced the archived file.
The saved FITS products retain the archived values.

## Notebook comparisons

[The notebook check](../scripts/check_notebooks.py) runs the pinned loader
and analysis cells in temporary copies. The original notebooks and products
stay unchanged. Set `SIGMANGO_WORKSPACE` and choose a writable scratch
directory outside the workspace and checkout. Use a new report directory.

```bash
export PYTHONPATH=src MPLBACKEND=Agg
python -B -m scripts.check_notebooks --workspace "$SIGMANGO_WORKSPACE" \
  --build P4-IC3392-20261214-v1 --scratch "$TMPDIR" \
  --report "$TMPDIR/notebook-check"
```

The private record `P4-consumers-IC3392-20261214-v1` contains the numerical
arrays, input and code identities, comparison report and SHA-256 checksums.
All 374 arrays agreed exactly over seven comparisons.

| Consumer | What was compared |
| --- | --- |
| Paper II | Pixel IDs and masks, chosen stellar fit, mass and SFR inputs, EW, uncertainties, WCS, component assignment and weighted profiles. All 12 regular IC3392 bins and all 21 bins from the mixed sample agreed. |
| Resolved SFMS | IC3392 returned 13,908 selected SF pixels for the 7000 SFH16 route and 13,888 at 8900. The pair split returned 87,590 for NGC4567 and 114,364 for NGC4568. |
| [Ke01 comparisons](../scripts/ke01_check.py) | IC3392 retained 3,750 bins, 80 mutual pairs, 40 strict pairs and 742 anchor spaxels. NGC4567_8 retained 27,323 bins, 306 mutual pairs, 219 strict pairs and 3,666 anchor spaxels. IDs, ratios, errors and weights agreed. |

IC3392 used the full `Galaxy` reader. The 7000 regular-first route had
62,968 usable pixels and the SFH16 route had 63,036. Comparing each with
its own input caught the difference even though both selected the same
SF pixels. The NGC4567_8 check used the local inherited measurements,
reconstructed regional views and real photometric segmentation. It tests
the split and the consumer, without claiming a native pair rebuild.

The Ke01 notebook emitted floating-point warnings during matrix
multiplication. An independent calculation using `einsum` checked all
31,073 tangent-plane centroids. The maximum coordinate difference was
zero. All sky coordinates were finite and each sum of spaxel weights
agreed with the number of anchor spaxels. The integrated MZR notebook's
log readers remain the catalogue comparison for P6.
