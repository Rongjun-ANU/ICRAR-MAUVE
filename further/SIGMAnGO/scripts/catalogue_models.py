"""Verify the native common apertures and fit the independently summed archive spectra."""

import json
import warnings

from astropy.io import fits
import numpy as np

from sigmango.config import GasSettings
from sigmango.geometry import check_grid
from sigmango.io import bpt_errors
from sigmango.io.fresh import (GAS_BALMER_COVARIANCE_VERSIONS, GAS_BPT_COVARIANCE_VERSIONS,
                               GAS_BPT_FLOOR_VERSIONS, GAS_FLOOR_MC_VERSIONS, reconstruct_model_masks)
from sigmango.io.inputs import Layout, read_config
from sigmango.io.provenance import digest, fingerprint
from sigmango.models import pyqz, nebulabayes, jy22
from sigmango.models.gas import _number
from sigmango.models.inputs import BinSpectra, LINE_NAMES
from sigmango.nebular.bpt import positive_errors
from sigmango.nebular.extinction import correct_resolved_lines
from sigmango.nebular.lines import spatial_bins, spatial_keep, read_gas
from sigmango.regions import BPT_LINES, line_quality, select_regions
from sigmango.surveys.mauve import Run

from . import apertures as ap
from . import catalogue_schema as cat
from .catalogue_spectra import plasma_gates, revised_c20, spectra
from .survey_catalogue import REGIONS


def native(work, d, blocks, extras, alias):
    """Reconstruct both region masks and six-line support without fitting any spatial model."""
    record = d["runs"][alias]
    run = Run(record["cube"], record["band"])
    layout = Layout.from_workspace(run, work.parent)
    folder = layout.build_dir(record["build"])
    path = folder / "manifest.json"
    if digest(path) != record["manifest_sha256"]:
        raise ValueError("Modified native manifest")
    doc = json.loads(path.read_text())
    prov = doc["provenance"]
    gas = doc["products"]["gas"]
    inputs = prov["inputs"]
    paths = {k: layout.ngist / run.folder / inputs[k]["name"] for k in ("mask", "spatial_binning", "gas_bin", "config")}
    if any(digest(p) != inputs[k]["sha256"] for k, p in paths.items()):
        raise ValueError("Different native inputs")
    config, _ = read_config(paths["config"], run, ("GAS",))
    settings = GasSettings(**prov["settings"]["gas"])
    bins, grid = spatial_bins(paths["spatial_binning"])
    keep = spatial_keep(paths["mask"], bins, grid)
    data = read_gas(paths["gas_bin"], config, bins, grid, keep)
    # Reconstruct the selections with the error prescription of this file.
    version = gas.get("schema")
    ebv, _, corrected = correct_resolved_lines(
        {k: data.raw[k] for k in LINE_NAMES}, data.velocity, settings,
        balmer_covariance=version in GAS_BALMER_COVARIANCE_VERSIONS, floor_mc=version in GAS_FLOOR_MC_VERSIONS)
    errors = zero = None
    if version in GAS_BPT_COVARIANCE_VERSIONS:
        errors = positive_errors(corrected, ebv, settings.rv, raw=data.raw)
    if version in GAS_BPT_FLOOR_VERSIONS:
        detected = {k: line_quality(*data.raw[k], cut=settings.cut, noise=settings.noise).detected
                    for k in BPT_LINES}
        zero = bpt_errors.decode(gas["metadata"], ebv, detected)
    masks = select_regions(data.raw, corrected, cut=settings.cut, noise=settings.noise,
                           ratio_errors=errors, floor_errors=zero).masks
    product = folder / gas["path"]
    if digest(product) != record["product_sha256"]:
        raise ValueError("Changed native gas product")
    with fits.open(product, memmap=False) as hdus:
        check_grid(hdus["NE_SII"].header, grid)
        for region in REGIONS:
            key = "HII+COMP" if region == "SF" and "HII+COMP" in hdus else region
            check_grid(hdus[key].header, grid)
            np.testing.assert_array_equal(masks[region], hdus[key].data)
        key = "MODEL_RAW_INPUT_OK" if "MODEL_RAW_INPUT_OK" in hdus else "JY22_VALID"
        check_grid(hdus[key].header, grid)
        if key == "JY22_VALID":
            model_ok = reconstruct_model_masks({key: hdus[key].data})["MODEL_RAW_INPUT_OK"]
        else:
            model_ok = hdus[key].data.astype(bool)
        gates = plasma_gates(data.raw, hdus["NE_SII"].data, record["coverage"])

    source = dict(location="provenance.inputs.gas_bin", native_name=paths["gas_bin"].name,
                  native_sha256=inputs["gas_bin"]["sha256"], manifest_sha256=record["manifest_sha256"],
                  available=list(data.coverage.lines), assumed_flux_units=data.assumed_units)
    total_id, = [key for key, a in d["apertures"].items() if a["run_id"] == record["run_id"]
                 and a["region"] == "total" and a["support"] == "per_line"]
    total = ap.spectrum(data.raw, np.ones_like(keep), settings=settings)
    total_block = blocks[total_id]
    if any(list((*total.raw[k], *total.corrected[k])) != total_block["measurements"][k] for k in LINE_NAMES):
        raise ValueError("Changed native strong-line input")
    prior, = [v["values"]["o_h"] for v in d["results"].values()
              if v["aperture_id"] == total_id and v["method_id"] == "D16"]
    revised_c20(d, total_id, total_block["source"], total, prior)
    checks = {}
    for region in REGIONS:
        selected = masks[region]
        common = ap.spectrum(data.raw, selected, common=True, settings=settings)
        np.testing.assert_array_equal(common.used, selected & model_ok)
        aid, = [k for k, v in d["apertures"].items() if v["run_id"] == record["run_id"]
                and v["support"] == "common6" and v["region"] == region]
        rebuilt, block = ap.register(d, alias, run.cube, None, region, "common6", bins, selected, common,
                                     blocks[aid]["source"], settings)
        if aid != rebuilt or fingerprint(block) != fingerprint(blocks[aid]):
            raise ValueError("Different aperture, raw or corrected sums, errors or extinction")
        original = gas["metadata"]["integrated"][region]
        for kind in ("raw", "corrected"):
            np.testing.assert_array_equal(ap.vectors(getattr(common, kind)), original[kind])
        ratios, cov = ap.ratios(common)
        jy, = [k for k, v in d["results"].items() if v["aperture_id"] == aid and v["method_id"] == "jy22"]
        np.testing.assert_allclose(ratios, extras[jy]["ratios"], rtol=1.e-14, atol=0)
        np.testing.assert_allclose(cov, extras[jy]["covariance"], rtol=1.e-14, atol=0)
        checks[region] = dict(ap.model_audit(data.raw, common, bins, record["area_kpc2"]),
                              aperture_id=aid, max_covariance_delta=float(np.max(abs(cov-extras[jy]["covariance"]))))
        spectra(d, blocks, alias, run.cube, None, region, bins, selected, data.raw, source, settings,
                gates=gates, skip_models=True)
    return checks


def fit_archive(d, blocks, extras):
    """Supply raw or singly corrected integrated inputs, keeping signed codes and failures."""
    audits = {}
    archive_runs = {r["run_id"] for r in d["runs"].values() if r.get("origin") == "inherited"}
    keys = [aid for aid, a in d["apertures"].items()
            if a["support"] == "common6" and a["run_id"] in archive_runs]
    for driver, start in ((pyqz, 2), (nebulabayes, 2), (jy22, 0)):
        name = driver.__name__.split(".")[-1]
        ready = [k for k in keys if blocks[k]["correction"]["state"] == "ready" or
                 (start == 0 and blocks[k]["correction"]["state"] == "invalid_corrected")]
        pairs = np.array([[[blocks[k]["measurements"][line][j] for line in LINE_NAMES]
                           for j in (start, start+1)] for k in ready]).reshape(-1, 2, 6)
        batch = BinSpectra(np.arange(len(ready)), pairs[:, 0], pairs[:, 1],
                           np.array([d["apertures"][k]["n_spax"] for k in ready], dtype=int))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", RuntimeWarning)
            fit = driver.fit_integrated(batch)
        np.testing.assert_array_equal(fit.bin_ids, batch.bin_ids)
        failures, recoveries = dict(fit.failures), dict(getattr(fit, "recoveries", ()))
        audits[name] = dict(fits=len(ready), skipped=len(keys)-len(ready), failures=len(failures),
                            recovered=len(recoveries), valid=int(np.sum(fit.results["valid"] == 1)),
                            warnings=sorted(set(str(w.message) for w in caught)))
        recipe = dict(model=driver.recipe(), input="raw" if start == 0 else "corrected",
                      law="Calzetti", rv=4.05, intrinsic=2.86)
        for aid in keys:
            if aid not in ready:
                cat.result(d, aid, name, "P6-summed-1", dict.fromkeys(fit.results),
                           source=blocks[aid]["source"], settings=recipe,
                           diagnostics=dict(status=blocks[aid]["correction"]["state"]))
        for i, aid in enumerate(ready):
            values = {field: _number(column[i]) for field, column in fit.results.items()}
            diag = dict(failure=failures.get(i), recovery_reason=recoveries.get(i),
                        warning_scope="report.model_fits." + name)
            if name == "pyqz" and values["flag"] == 8:
                diag["status"] = "off_grid"
            rid = cat.result(d, aid, name, "P6-summed-1", values, source=blocks[aid]["source"],
                             settings=recipe, diagnostics=diag)
            if name == "jy22":
                extras[rid] = dict(order=["N2", "S2", "R3"], ratios=fit.ratios[i].tolist(), unit="dex",
                                   covariance=fit.covariances[i].tolist(), covariance_unit="dex2")
    return audits
