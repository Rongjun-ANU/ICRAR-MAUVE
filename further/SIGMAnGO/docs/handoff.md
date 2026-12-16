# SIGMAnGO handoff · 16 December 2026

**Paused for discussion before P11.1.** Start here when Rongjun resumes
the project. Read the [current plan](superpowers/plans/2026-12-12-sigmango.md#current-work)
and [native FITS review](native-fits.md). The plan holds the only task
checklist. This note records where the discussion stopped.

## Agreed direction

1. **Build SIGMAnGO.** The priority for v0.1 is deciding what properties
   the software derives, checking the calculations and defining the contents,
   order and interpretation of the native FITS HDUs.
2. **Consider a first GitHub release.** After P11, review the software,
   documentation and portable examples for v0.1. P10 retains its historical
   number. No publication decision has been made.
3. **Use SIGMAnGO on CANFAR.** P12 covers the MAUVE-MUSE filesystem,
   permissions, batch processing, catalogue assembly and notebook migration.
   Retain the [operations work](operations.md). Use real experience to
   identify package improvements and prepare useful MAUVE example scripts
   for a separately reviewed GitHub update.

For example, pairing the SFH16 fit with the correct spatial bins affects
the scientific calculation. Locating those files on CANFAR belongs to the
survey workflow. The same distinction applies to calculating a quantity
inside a supplied aperture and choosing the MAUVE sample or segmentation.

## Where the evidence ends

P0–P9 have local evidence. All five P11 tasks remain open. The frozen
0.1.0rc1 package is a baseline. Its clean installation test covered a
synthetic EW calculation and optional module imports. A complete clean
scientific run remains open. See [installation](installation.md) and
[known limitations](known-limitations.md).

The initial FITS review checked names, order and the leading quality
section against the manifests of seven saved IC3392 files. It did not
recalculate the maps or settle the desired v0.1 layout. Use the P5B
stellar products and P525 gas and EW products. The [archive dictionary](data-dictionary.md)
describes inherited products. Native additions also come from the
[pipeline](../src/sigmango/pipeline.py) and [FITS writer](../src/sigmango/io/fresh.py).
Keep the original drivers, notebooks, archived files and dated results.

## Questions to bring back to Rongjun

- Which derived quantities are essential for v0.1? Which intermediate
  quantities and quality layers should be stored, reconstructed or
  referenced upstream? What must be usable from a FITS file alone?
- Within the current quality-first design, should errors and confidence
  intervals sit beside each measurement or in parallel blocks? Should
  continuous fit statistics accompany a model or its quality flags?
- Which uncertainty estimates can the inputs support? For example,
  the stellar fits lack reddening errors and the formal errors hold M/L
  and geometry fixed. How should a reader recognise these limits?
- Which integrated measurements belong in the reusable API? Review
  repeated-bin covariance for any advertised integrated uncertainties.
  The survey catalogue and its wiki joins can wait.
- Which recipes should v0.1 advertise? Revisit D15 (C20 O3S2 denominator)
  and D16 (red [O II] transitions), preserving the historical comparisons.
  Keep failed fits and missing measurements distinguishable.

## Suggested first discussion

Ask what else Rongjun wants to settle before choosing the layout.
The proposed review order is stellar → EW → gas → integrated measurements
→ consistency across products. The order and individual HDU changes are
still proposals.

Start with the [stellar calculation](stellar.md) and compare the three
19-HDU stellar files. Trace photometry, luminosity, M/L, mass and surface
density through [mass.py](../src/sigmango/stellar/mass.py). Present one
row per HDU with its current index and name, calculation and inputs,
units and dtype, uncertainty and validity, proposed action and rationale.
Record absent quantities separately. Discuss the table before changing
the writer, schema or stored products.

For the later gas review, see the separated SFR and C20 fields in the
[saved layout](native-fits.md). Treat the observed indices as examples
because wavelength coverage changes the field set.

## Resume prompt

> Resume SIGMAnGO from docs/handoff.md and the living plan. Start with
> the outstanding v0.1 design discussion and P11.1 stellar HDU review.
> Keep CANFAR operations and publication deferred. Preserve the frozen
> candidate and existing science products.
