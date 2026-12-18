# Native FITS review for v0.1

SIGMAnGO derives physical quantities from nGIST inputs and records them
with the information needed to interpret each measurement. For each
derived property, a user should be able to find the input requirements,
calculation, units, uncertainty, valid pixels and associated HDUs without
knowing how MAUVE stores files on CANFAR.

## What the saved products contain

The following counts come from the IC3392 FITS headers and matching
manifest order on 16 December 2026. The stellar files are the P5B
reference and the gas and EW files are the P525 reference. Counts
include the primary HDU at index 0. The ranges use Python indexing
and include both endpoints.

| Product | Run | Quality HDUs | Measurement HDUs | Total |
| --- | --- | --- | --- | ---: |
| Stellar | 7000 regular, 7000 SFH16 and 8900 regular, each | 1–5 | 6–18 | 19 |
| Gas | 7000 regular | 1–156 | 157–258 | 259 |
| Gas | 8900 regular | 1–181 | 182–299 | 300 |
| Hα EW | 7000 and 8900 regular, each | 1 | 2–4 | 5 |

These are observations of seven saved files. Line coverage changes
the available fields. Use EXTNAME for access. The existing
[data dictionary](data-dictionary.md) describes the inherited archive
and its migration rules. It cannot serve as a complete native HDU list.

## Resolved gas attenuation

New native gas files identify the resolved fallback with `EBVND = 0.0`
in the primary header. Earlier files without this keyword can contain
positive colour excesses from weak Hβ. The archive dictionary retains
the historical recipe.

Use `BALMER` to select measured decrements. Hα and Hβ must each pass
the raw S/N and flux comparisons (`CUT_SN` and `NOISE`, by default 3
and 20 in units of 10⁻²⁰ erg s⁻¹ cm⁻²). Other BPT lines play no role.
For a passing pair, a decrement at or below 2.86 gives zero colour
excess with a propagated uncertainty.

If either line fails and at least one Balmer flux or the stellar
velocity is finite, `GAS_E_BV_BD` is zero by assumption and
`GAS_E_BV_BD_ERR` is NaN. The corrected line HDUs retain the observed
fluxes and errors. Only `HA_SFR_INPUT` applies the Hα flux floor.
Where all three inputs are missing, both extinction HDUs remain NaN.
Integrated measurements still use the decrement of the summed raw fluxes.

## Decisions for the first software release

1. **What should be derived?** Inventory the stellar, gas and EW outputs
   from the calculations. Identify which are new measurements, original
   input references, quality diagnostics or views reconstructed from a
   shared map. Record omissions, including quantities without an error
   estimate. Include reusable integrated quantities where the software
   promises them. Keep survey joins and sample selection separate.
2. **How should users navigate a file?** Keep primary metadata first,
   followed by selections, classes and flags. Review measurement groups
   by physical quantity. In the 7000 gas example, L_HA, SFR_HA and
   LOG_SIGMA_SFR occupy 183–185, while SIGMA_SFR and HA_SFR_INPUT
   occupy 249–250. C20 estimates and errors occupy 193–206 and the
   weights and scatter diagnostics occupy 251–258. Review whether to
   place each family together and how to pair values with errors.
   Distinguish a quality flag from a continuous fit statistic explicitly.
3. **How is the order guaranteed?** The [layout](../src/sigmango/io/development.py)
   starts from archive fields, the [pipeline](../src/sigmango/pipeline.py)
   adds native fields and the [writer](../src/sigmango/io/fresh.py)
   appends additional Boolean masks in calculation order. Define one
   ordered native specification independent of the order in which
   calculations finish. Generate the native dictionary from it.
4. **What makes a file readable?** Specify the role of the primary
   header, companion manifest and upstream nGIST references. Document
   EXTNAME, unit, physical unit, scale, dtype, missing codes, mask
   polarity, WCS, recipe and uncertainty links. State which operations
   work from the FITS alone. Preserve a path to reading existing builds.
5. **What proves the implementation?** Compare reopened files against
   independent expectations for individual quantities and the complete
   ordered layout. Change input dictionary order, omit unavailable lines
   and deliberately introduce wrong units, flags and misplaced HDUs.
   Checking agreement with a manifest from the same writer alone cannot
   detect a shared mistake. Use synthetic fixtures for distributable
   tests and selected private references for scientific comparison.

## Where the software ends

The package needs a way to accept explicit inputs, scientific settings
and output locations. Correct pairing of SFH16 weights with regular
spatial bins affects the calculation. The directory names used to find
those files on a particular service belong in a survey adapter.
Likewise, summing a supplied aperture is a reusable operation. Choosing
the MAUVE membership, segmentation files and wiki columns is a survey
decision. Preserve those workflows in [operations](operations.md)
and [survey catalogue](survey-catalogue.md). Use real deployment
experience to propose later software changes with small test cases.
