# Unreleased · 2026-12-18

Resolved gas maps and catalogue reconstructions now assume zero
attenuation when either Balmer line fails selection. The extinction
error is NaN and the line errors retain their measured values.
New gas headers record `EBVND = 0.0`. The Hα SFR floor and integrated
decrement calculation are unchanged. See [native FITS](docs/native-fits.md#resolved-gas-attenuation).

# 0.1.0rc1 local candidate · 2026-12-15

First packaged reader, console entry point and synthetic continuum EW
example. Python support is limited to 3.13. The base follows the ICRAR
NumPy, Astropy and PyYAML versions. Stellar, plasma and grid dependencies
are optional. Install the stellar extra with capfit 2.6.6 for pPXF 9.4.2.

- Source runs retain checkout resources by default. The CLI now honours
  SIGMANGO_RESOURCES unless --resources is given. Set one for wheel runs.
  No automatic downloads or searches in the current directory.
- ARCHIVE-1 and FRESH-1 retain product schema 0.1, the only prior local
  schema supported. Galaxy opens the former and read_fresh the latter.
  FRESH-1 now rejects a different manifest schema or disagreeing SCHEMAV.
  New manifests include runtime.sigmango and installed source hashes.
  Older records without the software key remain readable. No fields removed.
- D10-1 and detail tables version 1 remain separate catalogue contracts.
  Use the full checkout for their builders. Recipe identity comes from
  settings, input and code hashes, calibration IDs and model metadata.
  Schema compatibility alone cannot establish recipe equivalence.
  Preserve the inherited recipes separately from the current Hα O3S2
  and four-transition red [O II] calculations. No numerical defaults changed.
- Preserve shared FITS images, native wide continuum counts and current
  execution order. No general resume. See [recipes](docs/recipes.md)
  for old wrapper arguments and [recovery](docs/troubleshooting.md)
  for incompatible products.
