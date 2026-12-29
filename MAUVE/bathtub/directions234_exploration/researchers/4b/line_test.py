"""Fixed-spectrum reweighting. Read existing maps and only write local CSVs."""
from pathlib import Path
import hashlib
import importlib.util
import sys
import warnings
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import FITSFixedWarning

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "direction1_consolidation"
sys.dont_write_bytecode = True
SPEC = importlib.util.spec_from_file_location("d1_coverage", SOURCE / "scripts/coverage.py")
reader = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(reader)
LINES = ["ha", "hb", "o3", "n2", "s1", "s2"]


def calibrate(s):
    ha, hb, o3, n2, s1, s2 = s
    o3n2 = np.log10(o3 / hb * ha / n2)
    y = np.log10(n2 / (s1 + s2)) + .264 * np.log10(n2 / ha)
    d16 = 8.77 + y + .45 * (y + .30)**5
    assert -1.1 <= o3n2 <= 1.7 and 7.63 <= d16 <= 9.23
    return np.array([8.533 - .214 * o3n2, d16])


def trial(d, name, label, n_high, n_all):
    # Weights count selected pixels of each bin on either side of the boundary.
    assert np.all((0 <= n_high) & (n_high <= n_all))
    flux = np.array([d[key] for key in LINES])
    high = (flux * n_high).sum(axis=1)
    total = (flux * n_all).sum(axis=1)
    low = (flux * (n_all - n_high)).sum(axis=1)
    np.testing.assert_allclose(high + low, total, rtol=1e-12)
    p = high / total
    ha, hb, o3, n2, s1, s2 = p
    ps = high[4:].sum() / total[4:].sum()
    y = np.log10(total[3] / total[4:].sum()) + .264*np.log10(total[3]/total[0])
    analytic = np.array([-.214*(o3 - hb + ha - n2),
                         (1+2.25*(y+.30)**4) * (n2-ps+.264*(n2-ha))])
    meta = dict(galaxy=name, split=label, pixels=int(n_all.sum()),
                high_pixels=int(n_high.sum()), bins=np.count_nonzero(n_all),
                ha_high_fraction=ha, dM13_dk_dt=analytic[0], dD16_dk_dt=analytic[1])
    entries, slopes = [], []
    for k in (-1, 0, 1):
        def summed(t):
            relative = 10.**(k*t)
            scale = 10.**t / (1.+ha*(relative-1.))
            weights = scale * (n_all + (relative-1.)*n_high)
            result = np.sum(weights*flux, axis=1)
            np.testing.assert_allclose(result, scale*(relative*high+low), rtol=1e-12)
            np.testing.assert_allclose(result[0]/total[0], 10.**t, rtol=1e-12)
            mean = np.average(d["z"], weights=weights*d["ha"])
            return result, np.r_[calibrate(result), mean]
        values = []
        for t in (-.1, 0., .1):
            s, z = summed(t)
            values.append(z)
            entries.append(dict(**meta, k=k, dlog10Ha=t, **dict(zip(LINES,s)),
                                M13=z[0], D16=z[1], Ha_mean_M13=z[2]))
        slope = (values[2] - values[0])/.2
        if k == 0:
            assert abs(slope).max() < 1.e-10
        test = (summed(1.e-4)[1][:2]-summed(-1.e-4)[1][:2])/2.e-4
        np.testing.assert_allclose(test, k*analytic, atol=1e-9, rtol=1e-7)
        slopes.append(dict(**meta, k=k, M13_per_dex=slope[0], D16_per_dex=slope[1],
                           Ha_mean_M13_per_dex=slope[2]))
    return entries, slopes


def run():
    reference = pd.read_csv(SOURCE/"tables/coverage.csv").set_index("galaxy")
    sample = reference.loc[reference.stage == 1]
    root = reader.FURTHER
    geom = pd.read_csv(root/"MAUVE_effective_radii.csv")
    with fits.open(root/"mauve_master_wiki_newclass.fits", mode="readonly") as h:
        master = pd.DataFrame([{k:r[k] for k in h[1].columns.names} for r in h[1].data])
    geom = geom.merge(master, left_on="galaxy", right_on="Galaxy", validate="one_to_one")
    selected = geom.loc[geom.galaxy.isin(sample.index)]
    assert set(selected.galaxy) == set(sample.index)
    assert (selected.mauve_infall_stage == 1).all()
    entries, slopes = [], []
    for g in selected.itertuples():
        files = {k:reader.product(root/"v3tk_v7.6.8_7000", g.notebook_product_id, v)
                 for k,v in reader.PRODUCTS.items()}
        _, _, d = reader.extract(g,files,root/"NGC4567_8_photometric_segmentation_7000.fits")
        digest = hashlib.sha256()
        for key, arr in sorted(d.items()):
            digest.update(key.encode()+np.ascontiguousarray(arr).tobytes())
        assert digest.hexdigest() == sample.loc[g.galaxy,"selected_sha256"]
        n_all = d["n_profile"] * np.isfinite(d["d16"])
        assert n_all.sum() > 0
        for label, inner in [
                ("r_lt_Re", d["n_annuli"][:,:4].sum(axis=1)*np.isfinite(d["d16"])),
                ("logSigma_ge_7.75", n_all*(d["logmass"]>=7.75))]:
            raw, results = trial(d, g.galaxy, label, inner, n_all)
            entries.extend(raw)
            slopes.extend(results)
        print(g.galaxy, int(n_all.sum()), "selected pixels, digest matches", flush=True)
    for filename, rows in [("line_sums",entries),("line_slopes",slopes)]:
        frame = pd.DataFrame(rows)
        frame.to_csv(HERE/f"{filename}.csv", index=False, float_format="%.14g")
    print(frame.loc[frame.k==1].to_string(index=False))


if __name__ == "__main__":
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        run()
