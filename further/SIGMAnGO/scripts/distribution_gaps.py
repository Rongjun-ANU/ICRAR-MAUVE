"""Diagnose survey Balmer error gaps and pyqz failures distinct from off-grid centres."""

from astropy.io import fits
import numpy as np

from sigmango.geometry import check_grid
from sigmango.io.inputs import CHECKOUT
from sigmango.nebular.lines import bin_mean, spatial_bins, spatial_keep

from . import survey_catalogue as survey
from .distribution_inputs import RECEIPT, check_receipt, outputs, write_json
from .spatial_metrics import incidence, low_sn, zone_counts, zones


def balmer_causes(ha, hb, ea, eb):
    invalid_flux = ~np.isfinite(ha) | ~np.isfinite(hb)
    invalid_error = ~np.isfinite(ea) | ~np.isfinite(eb) | (ea < 0.) | (eb < 0.)
    return dict(invalid_flux=invalid_flux, invalid_error=invalid_error,
                both_nonpositive=(ha <= 0) & (hb <= 0),
                ha_only_nonpositive=(ha <= 0) & (hb > 0),
                hb_only_nonpositive=(ha > 0) & (hb <= 0),
                invalid=invalid_flux | invalid_error | (ha <= 0) | (hb <= 0))


def other_failures(valid, flag, bins):
    bad = (valid == 0) & (flag != 8)
    if np.any(bad & (~np.isfinite(bins) | (bins < 0))):
        raise ValueError("Failure without a valid BINID")
    rows = []
    for code in np.unique(flag[bad]):
        ids, counts = np.unique(bins[bad & (flag == code)], return_counts=True)
        rows.extend(dict(code=int(code), bin=int(k), pixels=int(v)) for k, v in zip(ids, counts, strict=True))
    return rows


def trace(paths):
    bins, grid = spatial_bins(paths["mass"])
    footprint = spatial_keep(paths["mask"], bins, grid) & np.isfinite(bins) & (bins >= 0)
    with fits.open(paths["gas"], mode="denywrite") as g:
        def image(key):
            check_grid(g[key].header, grid)
            if g[key].shape != bins.shape:
                raise ValueError(f"Misaligned {key}")
            return g[key].data

        def raw(key):
            return bin_mean(image(key), bins, preserve_missing=True)

        ha, hb, ea, eb = (raw(k) for k in ("HA6562_FLUX", "HB4861_FLUX", "HA6562_FLUX_ERR", "HB4861_FLUX_ERR"))
        gates = balmer_causes(ha, hb, ea, eb)
        causes = {k: incidence(mask & footprint, bins, footprint) for k, mask in gates.items()}
        observed = ~np.isfinite(image("GAS_E_BV_BD_ERR")) & footprint
        expected = gates["invalid"] & footprint
        differences = {"reddening": int((expected ^ observed).sum())}
        for line in ("HA6562", "HB4861"):
            gap = (np.isfinite(image(line + "_FLUX_CORR")) & ~np.isfinite(image(line + "_FLUX_ERR_CORR"))
                   & footprint)
            differences[line] = int((gap ^ observed).sum())
        regions = {r: np.isfinite(image("HB4861_FLUX_CORR_" + r)) for r in survey.REGIONS}
        areas = zones(bins, footprint, *low_sn(ha, ea), regions)
        failures = {r: other_failures(image("PYQZ_VALID_" + r), image("PYQZ_FLAG_" + r), bins)
                    for r in survey.REGIONS}
        report = dict(causes=causes, disagreements=differences, other_pyqz=failures,
                      error_gaps=zone_counts(observed, bins, areas))
        diagnostic = np.select((observed, footprint), (2, 1), default=0).astype("u1")
        return report, diagnostic


def audit(snapshot, folder):
    if folder.exists():
        raise FileExistsError(folder)
    for name in ("distribution_gaps", "distribution_inputs", "spatial_metrics"):
        snapshot.files.sha(CHECKOUT / "scripts" / (name + ".py"))
    results, maps = {}, {}
    for cube in sorted(snapshot.cases["inherited"]["ew_counts"]):
        paths = survey.files(cube)
        for key in ("gas", "mass", "mask"):
            snapshot.check(paths[key])
        results[cube], maps[cube] = trace(paths)
    folder.mkdir(mode=0o700, exist_ok=False)
    write_json(folder / "metrics.json", dict(profile="P7-SPATIAL-1", lane="gaps", parent=RECEIPT,
               workspace=str(snapshot.root), files=snapshot.files.finish(), rows=results))
    with (folder / "images.npz").open("xb") as stream:
        np.savez_compressed(stream, **maps)
    names = ("metrics.json", "images.npz")
    (folder / "SHA256SUMS").write_text(outputs(folder, names))
    check_receipt(folder, names)
    print("Survey Balmer checks", len(results), flush=True)
