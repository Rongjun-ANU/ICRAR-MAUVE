"""Recompute supported Te branches from archived corrected pairs and measured density."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from textwrap import dedent

from astropy.io import fits
import numpy as np

from sigmango import Galaxy
from sigmango.coverage import FIELD_METHOD, REQUIRED
from sigmango.io.inputs import CHECKOUT
from sigmango.metallicity.direct_method import derive_temperatures

from .check_baseline import DRIVER
from .compare_products import compare_image
from .reference_support import binned_values


def frozen_reference(coverage, raw, corrected, density, cut, noise, region, *, numerical=False):
    """Independent same-runtime control from the hash-pinned original IC3392 driver.

    Execute just its original in-band expressions. No CLI, resource discovery,
    density lookup, fits for other methods or original writers are invoked.
    The optional numerical comparison removes raw detection and K25 range
    cuts, and uses four decimal wavelengths independently of the level IDs.
    """
    import pyneb as pn

    source = (CHECKOUT / "SFR+Z.py").read_bytes()
    if sha256(source).hexdigest() != DRIVER:
        raise ValueError("Unexpected frozen driver revision")
    if not coverage.supports("TE_NII") or coverage.supports("TE_SIII_BR24"):
        raise ValueError("Only the two archived IC3392 input configurations have a reference")
    lines = source.decode().splitlines(keepends=True)
    if numerical:
        # Retain the expression, relax only its domain. Do not use this
        # modified control for comparisons against historical products.
        for i in range(2086, 2106):
            lines[i] = lines[i].replace("te_nii >= 8000.0", "te_nii >= 1000.0").replace(
                "te_nii <= 13000.0", "te_nii <= 30000.0")
        lines[4752] = lines[4752].replace("L(7318)+L(7319)+L(7329)+L(7330)",
                                          "L(7318.92)+L(7319.99)+L(7329.67)+L(7330.73)")
    names = dict(np=np, cut=cut, noise=noise, region_mask=region, NE_SII=density[0],
                 NE_SII_ERR=density[1], PYNEB_N2=pn.Atom("N", 2))

    def evaluate(start, end):
        exec(dedent("".join(lines[start - 1:end])), names)

    evaluate(1624, 1721)  # Original detection, ratio and temperature helpers.
    evaluate(1952, 2106)  # Ionic abundances and uncertainty propagation.
    if numerical:
        names["line_detection_mask"] = lambda flux, err: np.ones_like(flux, dtype=bool)
    names["TE_DETECTED"] = {k: names["line_detection_mask"](*v) for k, v in raw.items()}
    for line in raw:
        for suffix, data in (("", raw), ("_corr", corrected)):
            names[line + "_FLUX" + suffix], names[line + "_FLUX_ERR" + suffix] = data[line]
    evaluate(4438, 4441)  # [N II] sum
    evaluate(4456, 4456)  # [S II] detection
    evaluate(4514, 4522)  # [N II] ratio
    evaluate(4563, 4574)  # Common and [N II] detections
    evaluate(4586, 4637)  # Temperature and K25 gate
    if numerical:
        names["nii_k25_valid"] = np.isfinite(names["te_nii"])
    evaluate(4777, 4781)  # K25 abundance
    if coverage.supports("NII_OII7325"):
        names.update(PYNEB_O2=pn.Atom("O", 2), PYNEB_O3=pn.Atom("O", 3))
        evaluate(4442, 4454)
        evaluate(4532, 4560)
        evaluate(4580, 4581)
        evaluate(4585, 4585)
        evaluate(4684, 4692)
        evaluate(4702, 4712)
        evaluate(4744, 4775)
    result = {k.upper().replace("O_DOUBLEPLUS_", "O_DPLUS_"): v for k, v in names.items()
              if k.startswith(("te_", "o_", "nii_")) and isinstance(v, np.ndarray)}
    result["COMMON_TE"] = names["common_te"]
    result.update({k + "_DETECTED": v for k, v in names["TE_DETECTED"].items()})
    return result


def compare(galaxy):
    import pyneb

    coverage = galaxy.coverage
    with fits.open(galaxy.directory / galaxy._products["gas"][1]["path"]) as hdus:
        cut, noise = hdus[0].header["CUT_SN"], hdus[0].header["NOISE"]
    needed = sorted({line for method, lines in REQUIRED.items()
                     if coverage.supports(method) and method != "NE_SII" for line in lines})
    raw = {k: tuple(binned_values(galaxy.bins, galaxy.legacy(k + p), galaxy.mask["KEEP"])
                    for p in ("_FLUX", "_FLUX_ERR")) for k in needed}
    corrected = {k: (galaxy.gas[k + "_FLUX_CORR"], galaxy.gas[k + "_FLUX_ERR_CORR"]) for k in needed}
    density = (galaxy.gas["NE_SII"], galaxy.gas["NE_SII_ERR"])
    atoms = []

    def create(element, stage):
        atoms.append(element + str(stage))
        return pyneb.Atom(element, stage)

    result = derive_temperatures(coverage, raw, corrected, density, cut=cut, noise=noise,
                                 atom_factory=create, legacy_oii=True)
    report = dict(band=galaxy.band, build=galaxy.provenance["build"], pyneb=pyneb.__version__,
                  atoms=atoms, compared=0, maps={}, missing=coverage.describe()["methods"],
                  archive_differences={}, runtime_differences={}, driver=DRIVER)
    control = {region: frozen_reference(coverage, raw, corrected, density, cut, noise, galaxy.mask[region])
               for region in ("HII", "SF")}
    layout = galaxy._layouts["gas"]
    union = galaxy.mask["HII"] | galaxy.mask["SF"]
    for name, sources in layout.sources.items():
        method = FIELD_METHOD.get(name.removesuffix("_ERR"))
        if not method or method == "NE_SII":
            continue
        values = result[name]
        gate = result[{"TE_NII": "NII_TE_VALID", "TE_SIII_BR24": "SIII_TE_VALID"}.get(
            method, method + "_VALID")]
        flag = name.endswith("_VALID")
        finite = np.isfinite(values) if not flag else values
        counts = dict(available=int(finite.sum()), outside_union=int((finite & ~union).sum()))
        for field in sources:
            support = galaxy.mask[field.selection] & gate
            expected = galaxy.legacy(field.name)
            actual = support.astype(field.dtype) if flag else np.where(support, values, np.nan)
            local = control[field.selection][name].astype(field.dtype, copy=False)
            for label, target in (("archive", expected), ("runtime", local)):
                comparison = compare_image(target, actual)
                if comparison["different"]:
                    report[label + "_differences"][field.name] = comparison
            counts[field.selection] = int((support & finite).sum())
            report["compared"] += 1
        report["maps"][name] = counts
    if set(result) - {"NII_TE_VALID", "SIII_TE_VALID"} != set(report["maps"]):
        raise ValueError("Unregistered or unsupported temperature output")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--build", required=True)
    args = parser.parse_args()
    failed = False
    for band in (7000, 8900):
        galaxy = Galaxy("IC3392", band=band, workspace=args.workspace, build=args.build)
        report = compare(galaxy)
        print(json.dumps(report, sort_keys=True), flush=True)
        failed |= bool(report["runtime_differences"] or report["archive_differences"])
    if failed:
        raise SystemExit("Numerical differences recorded. See archive_differences and runtime_differences.")


if __name__ == "__main__":
    main()
