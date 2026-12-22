"""Replay the 7000 pair's C20 maps on inherited lines and verify the component apertures."""

import argparse
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from sigmango.geometry import check_grid
from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest, fingerprint
from sigmango.metallicity.curti20 import METHODS, calculate_v1
from sigmango.metallicity.strong_lines import abundances
from sigmango.pipeline import sources
from sigmango.regions import BPT_LINES

from .check_notebooks import PAIR, PAIR_SEG, MIXED, pair_masks, paths_for
from .compare_products import compare_image


def apertures(labels, bins):
    """Mixed spaxels stay separate even in bins that also contain one galaxy."""
    members = {"NGC4567": 1, "NGC4568": 2, "mixed": 0}
    usable = np.isfinite(bins) & (bins >= 0)
    if (labels.shape != bins.shape or not np.array_equal(np.isfinite(labels), usable)
            or not np.isin(labels[usable], list(members.values())).all()):
        raise ValueError("Different pair segmentation labels or footprint")
    assigned = {k: np.unique(bins[labels == v]) for k, v in members.items()}
    if np.intersect1d(assigned["NGC4567"], assigned["NGC4568"]).size:
        raise ValueError("A spatial bin spans both galaxies")
    mixed = assigned["mixed"]
    crossing = sum(np.intersect1d(assigned[k], mixed).size for k in ("NGC4567", "NGC4568"))
    return members, int(np.unique(bins[usable]).size), int(crossing)


def check(project):
    paths = paths_for(project / "v3tk_v7.6.8_7000", PAIR, MIXED)
    paths["segmentation"] = project / PAIR_SEG
    masks = pair_masks(paths)
    with (fits.open(paths["segmentation"]) as seg, fits.open(paths["mass"]) as mass,
          fits.open(paths["gas"]) as gas, fits.open(paths["mask"]) as spatial):
        if len(seg) != 1 or seg[0].verify_checksum() != 1 or seg[0].verify_datasum() != 1:
            raise ValueError("Expected the checksummed 7000 photometric primary")
        header = seg[0].header
        if [header[k] for k in ("LABEL0", "LABEL1", "LABEL2", "MIXLO", "MIXHI")] != [0, 1, 2, .2, .8]:
            raise ValueError("Unexpected pair convention")
        labels, bins = seg[0].data, mass["BINID"].data
        check_grid(mass["BINID"].header, header)
        members, nbin, crossing = apertures(labels, bins)
        np.testing.assert_equal(np.isfinite(labels), spatial["MASKFILE"].data["MASK"].reshape(labels.shape) == 0)

        def read(key):
            check_grid(gas[key].header, header)
            if gas[key].shape != labels.shape:
                raise ValueError(f"Wrong pair image grid for {key}")
            return gas[key].data

        lines = {k: (read(k + "_FLUX_CORR"), read(k + "_FLUX_ERR_CORR")) for k in BPT_LINES}
        metals, _ = abundances(lines)
        old = calculate_v1(lines, metals["O_H_D16"], o3s2_balmer="HB4861")
        dominant = "COMBINED_C20_METHOD"
        results = {dominant: compare_image(read(dominant), old[dominant])}
        for name in (*METHODS, "COMBINED"):
            key = f"O_H_{name}_C20"
            for region in ("HII", "SF"):
                selected = masks[region] & old[key + "_VALID"]
                for suffix in ("", "_ERR"):
                    field = key + "_" + region + suffix
                    results[field] = compare_image(read(field), np.where(selected, old[key + suffix], np.nan))

        support = {}
        for galaxy, code in members.items():
            select = labels == code
            counts = {region: int((select & np.isfinite(read("O_H_COMBINED_C20_" + region))).sum())
                      for region in ("HII", "SF")}
            support[galaxy] = dict(label=code, pixels=int(select.sum()), **counts)
        outside = int(((read(dominant) >= 0) & ~masks["HII"] & ~masks["SF"]).sum())
    return dict(cube=PAIR, band="7000", inputs="inherited corrected lines and SFH16 spatial bins",
                o3s2_denominator="HB4861", comparisons=results, bins=nbin, mixed_boundary_bins=crossing,
                support=support, outside_regions=outside, source_digest=fingerprint(sources()),
                scripts={k: digest(CHECKOUT / "scripts" / (k + ".py")) for k in
                         ("check_pair_c20", "check_notebooks", "compare_products", "reference_support")},
                files={k: digest(paths[k]) for k in ("mass", "gas", "mask", "segmentation")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--further", type=Path, default=CHECKOUT.parent)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    result = check(args.further)
    with args.report.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print(result["support"], result["mixed_boundary_bins"], result["outside_regions"])
    for key, diff in result["comparisons"].items():
        if diff["different"]:
            print(key, diff["different"], diff["coverage_changes"], diff["max_abs"])
    if any(d["coverage_changes"] or d["status"] == "no_coverage" or d["max_abs"] > 1.e-10
           for d in result["comparisons"].values()):
        raise ValueError("Pair coverage changed or the maximum residual exceeds 1e-10")
