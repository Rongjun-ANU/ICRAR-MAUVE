"""Replay the pinned Ke01 reader and matching calculations on one 7000 cube."""

import hashlib
import json
from pathlib import Path
import re
from textwrap import dedent

import numpy as np

from .consumer_rules import NOTEBOOKS, PAIR_SEG


def _load(cells, paths):
    """Execute reviewed code only. Probes copy intermediate arrays before they disappear."""
    source = json.dumps({str(i): text for i, text in cells.items()}, sort_keys=True)
    if hashlib.sha256(source.encode()).hexdigest() != NOTEBOOKS["ke"][1]:
        raise ValueError("Ke01 notebook source or cell positions changed")
    gas = Path(paths["gas"])
    name = re.fullmatch(r"(.+)_gas_bin_maps_further\.fits(?:\.gz)?", gas.name, re.I)
    if not name:
        raise ValueError("Ke01 expects the original gas BIN product name")
    cube = name[1].upper()
    mask = gas.with_name(cube + "_mask.fits")
    if not mask.is_file():
        raise FileNotFoundError(f"Missing adjacent Ke01 reference mask {mask}")
    if "mask" in paths and not mask.samefile(paths["mask"]):
        raise ValueError("Ke01 would read a different adjacent mask")
    root = Path(__file__).resolve().parents[2]
    if cube == "NGC4567_8" and "segmentation" in paths:
        seg = Path(paths["segmentation"])
        if seg.name != PAIR_SEG:
            raise ValueError(f"Ke01 requires {PAIR_SEG}")
        root = seg.parent

    seen, errors = {}, {}
    env = dict(ROOT=root, _seen=seen, _errors=errors, print=lambda *args: None)
    # Line numbers are 1-based and inclusive, checked against the P0.6 pin above.
    def replay(cell, *spans):
        lines = cells[cell].splitlines()
        code = "\n".join(dedent("\n".join(lines[start-1:end])) for start, end in spans)
        exec(compile(code, f"<Ke01 cell {cell}>", "exec"), env)

    replay(2, (4, 6), (8, 8), (12, 12), (19, 23))
    loader = cells[4].splitlines()
    loader[35-1] += '\n        _seen["unmasked"] = good.copy()'
    loader[89-1] += '\n            _errors[line] = e[keep]'
    loader[105-1] += '\n        _seen.update(ids=ids, good=good, inv=inv, keep=keep, raw=raw, detected=detected)'
    exec(compile("\n".join(loader), "<Ke01 cell 4>", "exec"), env)
    env["bins"] = env["load_galaxy"](cube, gas)
    exec(compile(cells[7], "<Ke01 cell 7>", "exec"), env)
    replay(8, (1, 8), (11, 14), (16, 16))
    replay(18, (1, 2), (11, 27), (37, 37))
    replay(27, (3, 11))
    return env, replay


def run_ke01(cells: dict[int, str], paths: dict[str, Path]) -> dict[str, np.ndarray]:
    """Compare the Ke01 consumer on one cube, including its individual components.

    Cells 2/4 use masked gas-bin means and native flux/error cuts (CUT_SN and
    NOISE, defaults 3 and 20 in 1e-20 erg s^-1 cm^-2). Ratios are corrected
    log10 values in dex. Cells 7/8/18 find mutual centroid neighbours with
    1e-7 arcsec ties, drop reversals and select references below both curves.
    Cell 27 divides each above-bin's unmasked spaxels among its strict links
    and fits with sqrt(weight). Pair columns give component (0 for a single
    galaxy), plane bits (N2=1, S2=2), above ID and below ID. Pixels use C order.
    """
    env, replay = _load(cells, paths)
    bins, pairs, seen = env["bins"], env["pairs"], env["_seen"]
    selected = np.zeros_like(seen["good"])
    selected[seen["good"]] = seen["keep"][seen["inv"]]
    labels = {name: i for i, name in env["PAIR_LABELS"].items()}

    def components(table):
        return np.array([labels.get(galaxy, 0) for galaxy in table.galaxy], dtype=int)

    def links(table):
        plane = table.plane.map({"N2": 1, "S2": 2, "N2+S2": 3, "S2+N2": 3})
        return np.column_stack((components(table), plane, table.bin_id_above, table.bin_id_below))

    result = dict(gas_bin_id=seen["ids"], unmasked=seen["unmasked"], good_pixels=seen["good"],
                  selected_pixels=selected, pixel_id=np.flatnonzero(selected),
                  pixel_bin_id=np.rint(seen["ids"][selected]).astype(int),
                  bin_component=components(bins), candidate_pairs=links(pairs),
                  mutual_pairs=links(env["selected"]), union_pairs=links(env["groups"]["union"]),
                  strict_pairs=links(env["strict_pairs"]), spaxel_weights=env["spaxel_weights"],
                  n_spaxels=np.array([env["n_spaxels"]]), n_galaxies=np.array([env["n_galaxies"]]))
    # A gas BIN_ID belongs to one component after the notebook excludes mixed bins.
    for end, label in (("above", "anchor"), ("below", "reference")):
        pixels = np.zeros_like(selected)
        pixels[selected] = np.isin(result["pixel_bin_id"], env["strict_pairs"]["bin_id_" + end])
        result[label + "_pixels"] = pixels
        result[label + "_pixel_id"] = np.flatnonzero(pixels)
    if result["anchor_pixel_id"].size != env["n_spaxels"]:
        raise ValueError("Ke01 pooled weights disagree with the unmasked anchor pixels")
    for name in ("bin_id", "npix", "x_pix", "y_pix", "east_arcsec", "north_arcsec", "ra_deg",
                 "dec_deg", "cut_sn", "cut_flux", "dist_mpc", "N2", "S2", "O3"):
        result[name] = bins[name].to_numpy()
    for line in env["LINES"]:
        result[line + "_raw"] = seen["raw"][line][seen["keep"]]
        result[line + "_error"] = env["_errors"][line]
        result[line + "_detected"] = seen["detected"][line][seen["keep"]]
        for suffix in ("_sn", "_corr"):
            result[line + suffix] = bins[line + suffix].to_numpy()
    for plane in env["CURVE"]:
        result[plane + "_side"] = env["side"](bins[plane], bins.O3, plane)
    for column in ("above_to_below", "below_to_above", "above_choices", "below_choices",
                   "mutual", "unique_mutual", "closest_any", "shared_edge", "touching_mutual",
                   "sep_arcsec", "sep_pc", "delta_N2", "delta_S2", "delta_O3"):
        result["pair_" + column] = pairs[column].to_numpy()
    for ratio in env["RATIOS"]:
        env["ratio"] = ratio
        replay(27, (18, 23))
        for key in ("x", "y", "covariance", "correlation", "grid", "linear_fit"):
            result[f"pooled_{ratio}_{key}"] = np.atleast_1d(env[key])
    return result
