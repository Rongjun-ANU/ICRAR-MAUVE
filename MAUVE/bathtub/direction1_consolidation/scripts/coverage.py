"""Read-only Paper II sample, chemical support and gas-bin extraction.

From the consolidation directory, run python scripts/coverage.py --bins CACHE.
CACHE receives one disposable npz per galaxy, one row per unique selected
gas BIN_ID. n counts selected native pixels, n_annuli partitions n_profile.
Fluxes are per pixel in 1e-20 erg/s/cm^2. x,y are zero-based pixel centroids,
r is elliptical R/Re and phi is measured from the catalogue PA towards PA+90
in the scaled ellipse. Log surface densities use kpc^-2. z is the stored
M13 12+log10(O/H) and d16 the stored alternative. Raw and corrected line
names are raw_ha etc. and ha etc. respectively. ez, esfr, cov_z_sfr use the
local derivative of the clipped Balmer correction and independent raw errors.
No line or abundance maps are fitted or overwritten.
"""
from pathlib import Path
import argparse
from datetime import datetime, timezone
import hashlib
import json
import warnings

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from astropy.wcs.utils import proj_plane_pixel_scales

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "tables"
FURTHER = ROOT.parents[2] / "further"
LINES = dict(ha="HA6562", hb="HB4861", o3="OIII5006", n2="NII6583",
             s1="SII6716", s2="SII6730")
PAIR = {"NGC4567": 1, "NGC4568": 2}
PRODUCTS = dict(mass=["spatial_binning_maps_further"], gas=["gas_bin_maps_further"],
                ew=["proxy_ew_maps_further", "proxy_ew_maps"], sfh=["sfh_maps"], mask=["mask"])
PIXEL = 0.2  # arcsec
FWHM = 1.0   # Paper II nominal seeing, arcsec, not an individual PSF measurement
SIGMA2FWHM = np.sqrt(8*np.log(2.0))


def product(folder, cube, suffixes):
    for variant in ("", "_SFH16"):
        where = folder / (cube + variant)
        if not where.is_dir():
            continue
        files = {p.name.lower(): p for p in where.iterdir() if p.is_file()}
        for prefix in (cube, cube + variant):
            for suffix in suffixes:
                for ending in (".fits", ".fits.gz"):
                    key = (prefix + "_" + suffix + ending).lower()
                    if key in files:
                        return files[key]
    raise FileNotFoundError((cube, suffixes))


def map_data(path, key):
    with fits.open(path, mode="readonly", memmap=True) as h:
        return np.array(h[key].data, dtype=float), WCS(h[key].header).celestial


def same_grid(reference, other, shape):
    ny, nx = shape
    xx = [0, nx-1, 0, nx-1, (nx-1)/2]
    yy = [0, 0, ny-1, ny-1, (ny-1)/2]
    assert reference.has_celestial and other.has_celestial
    a, b = (w.pixel_to_world(xx, yy) for w in (reference, other))
    assert (a.separation(b).arcsec < 0.05).all()
    assert np.allclose(proj_plane_pixel_scales(reference)*3600, PIXEL)


def ellipse(wcs, x, y, g):
    # Same tangent plane and effective semiaxes as the plotted Paper II notebook.
    ra, dec = np.deg2rad(wcs.pixel_to_world_values(x, y))
    ra0, dec0, pa = np.deg2rad([g.center_ra_deg, g.center_dec_deg, g.pa_deg_east_of_north])
    dra = (ra - ra0 + np.pi) % (2*np.pi) - np.pi
    scale = 206264.806247/(np.sin(dec0)*np.sin(dec)+np.cos(dec0)*np.cos(dec)*np.cos(dra))
    east = scale*np.cos(dec)*np.sin(dra)
    north = scale*(np.cos(dec0)*np.sin(dec)-np.sin(dec0)*np.cos(dec)*np.cos(dra))
    u = (east*np.sin(pa)+north*np.cos(pa))/g.a_re_arcsec
    v = (east*np.cos(pa)-north*np.sin(pa))/g.b_re_arcsec
    return u, v


def calzetti(w):
    return 4.05 + 2.659*np.where(w < .63, -2.156+1.509/w-.198/w**2+.011/w**3,
                                 -1.857+1.040/w)


def formal(d, err):
    # Analytic propagation from the same four *raw* fluxes. A zero derivative
    # below Case B follows the pipeline floor. No calibration scatter included.
    ka, kb, ko, kn = calzetti(np.array([.6562, .4861, .5006, .6583]))
    active = d["raw_ha"] > 2.86*d["raw_hb"]
    a = np.where(active, (ko-kn)/(kb-ka), 1.)
    b = np.where(active, ka/(kb-ka), 0.)
    va, vb, vo, vn = [(err[k]/d["raw_"+k]/np.log(10.))**2 for k in ("ha","hb","o3","n2")]
    d["ez"] = .214*np.sqrt(vo+vn+a*a*(va+vb))
    d["esfr"] = np.sqrt((1+b)**2*va+b*b*vb)
    d["cov_z_sfr"] = -.214*a*((1+b)*va+b*vb)
    assert np.all(np.abs(d["cov_z_sfr"]) <= d["ez"]*d["esfr"])
    d["sn_min"] = np.minimum.reduce([d["raw_"+k]/err[k] for k in LINES])


def resolution(binmap, ids):
    # Area and mean of the two Cartesian variances of each full bin footprint.
    yy, xx = np.nonzero(np.isfinite(binmap) & (binmap >= 0))
    grid = binmap[yy,xx].astype(np.int64)
    total = np.bincount(grid)[ids]
    def variance(x):
        mean = np.bincount(grid, x)[ids]/total
        return np.bincount(grid, x*x)[ids]/total - mean**2
    v = .5*(variance(xx)+variance(yy)) + 1/12  # pixel top-hat
    return total, v


def bin_area(total, variance, fwhm):
    # Count selected area in nominal Gaussian resolution elements, capped at
    # one per full gas bin. This is a sampling proxy, not degrees of freedom.
    return np.maximum(total, 2*np.pi*(variance+(fwhm/PIXEL/SIGMA2FWHM)**2))


def extract(g, files, pair_path):
    mass, ref = map_data(files["mass"], "LOGMASS_SURFACE_DENSITY")
    def read(key, name):
        data, wcs = map_data(key, name)
        assert data.shape == mass.shape
        same_grid(ref, wcs, mass.shape)
        return data
    ew = read(files["ew"], "PROXY_EWHA")
    snr = read(files["sfh"], "SNR_POSTFIT")
    with fits.open(files["mask"], mode="readonly") as mask:
        use = mask["MASKFILE"].data["MASK"].reshape(mass.shape) == 0
    use &= np.isfinite(mass) & np.isfinite(snr) & (snr > 25)
    q = np.sqrt(.96*np.cos(np.deg2rad(g.inclination_deg))**2+.04)
    shift = 0.
    if g.galaxy in PAIR:
        label = read(pair_path, 0)
        assert np.all(np.isnan(label) | np.isin(label,[0,1,2]))
        use &= label == PAIR[g.galaxy]
        shift = np.log10(q)
    with fits.open(files["gas"], mode="readonly", memmap=True) as h:
        hdr = h[0].header
        assert hdr["DUSTLAW"].lower() == "calzetti" and hdr["BPTMODE"].lower() == "both"
        assert (hdr["CUT_SN"], hdr["NOISE"], hdr["DIST_MPC"]) == (3,20,16.5)
        assert hdr["O3S2DEN"].upper() == "HA6562"  # product refresh marker
        same_grid(ref, WCS(h["BIN_ID"].header).celestial, mass.shape)
        binmap = h["BIN_ID"].data
        use &= np.isfinite(binmap)
        yy, xx = np.nonzero(use)
        def data(key):
            assert h[key].shape == mass.shape
            return h[key].data[yy,xx].astype(float)
        u,v = ellipse(ref, xx, yy, g)
        radius = np.hypot(u,v)
        assert np.isfinite(radius).all()
        density = mass[yy,xx] + shift
        ii = data("BIN_ID")
        assert (ii >= 0).all() and (ii == np.floor(ii)).all()
        logsfr = data("LOGSFR_SURFACE_DENSITY_HII") + shift
        disp2 = data("HA6562_SIGMA")**2-data("HA6562_SIGMA_CORR")**2
        ew = ew[yy,xx]
        sf = (np.isfinite(logsfr) & np.isfinite(ew) & (ew>6) & (disp2>0) & (disp2<45**2))
        ok = sf.copy()
        for k,line in LINES.items():
            raw, error, flux = (data(line+s) for s in ("_FLUX", "_FLUX_ERR", "_FLUX_CORR"))
            ok &= (np.isfinite(raw) & np.isfinite(error) & (error>0) &
                   (raw/error>=3) & (raw>=20) & np.isfinite(flux) & (flux>0))
        six = ok.copy()
        ok &= (data("NII_BPT")==1) & (data("SII_BPT")==1)
        strict = ok.copy()
        z = data("O_H_O3N2_M13_HII")
        ok &= np.isfinite(z)
        ids, first, group, n = np.unique(ii[ok].astype(np.int64), return_index=True,
                                         return_inverse=True, return_counts=True)
        def collapse(values):
            sub = values[ok]
            assert np.array_equal(sub, sub[first][group], equal_nan=True)
            return sub[first]
        def centroid(values):
            return np.bincount(group,values[ok])/n
        d = dict(id=ids, x=centroid(xx), y=centroid(yy), n=n,
                 r=np.hypot(centroid(u),centroid(v)), phi=np.arctan2(centroid(v),centroid(u)),
                 logmass=collapse(density), logsfr=collapse(logsfr), z=collapse(z),
                 d16=collapse(data("O_H_D16_HII")))
        err = {}
        for k,line in LINES.items():
            d[k] = collapse(data(line+"_FLUX_CORR"))
            d["raw_"+k] = collapse(data(line+"_FLUX"))
            err[k] = collapse(data(line+"_FLUX_ERR"))
            assert np.isclose((n*d[k]).sum(), data(line+"_FLUX_CORR")[ok].sum(), rtol=1e-11)
        formal(d,err)
        # Reconstruct both diagnostics and the per-native-pixel SFR convention.
        o3n2 = np.log10(d["o3"]/d["hb"]/(d["n2"]/d["ha"]))
        assert ((o3n2>=-1.1) & (o3n2<=1.7)).all()
        assert np.allclose(d["z"], 8.533-.214*o3n2, rtol=0, atol=1e-10)
        proxy = np.log10(d["n2"]/(d["s1"]+d["s2"]))+.264*np.log10(d["n2"]/d["ha"])
        alternative = 8.77 + proxy + .45*(proxy+.30)**5
        assert np.allclose(d["d16"], np.where((alternative>=7.63) & (alternative<=9.23),
                                               alternative, np.nan), equal_nan=True)
        coeff = 4*np.pi*hdr["SFRCOEF"]*1e-20*(3.0856775814913673e21/np.deg2rad(PIXEL/3600))**2
        assert np.allclose(d["logsfr"],np.log10(q*coeff*d["ha"]),rtol=0,atol=1e-5)
        total, variance = resolution(binmap, ids)
        assert (total>=n).all()
    area = bin_area(total, variance, FWHM)
    d["n_eff"] = n/area
    d["fwhm_pc"] = 1000*g.kpc_per_arcsec*np.sqrt(FWHM**2+SIGMA2FWHM**2*PIXEL**2*variance)
    meta = dict(galaxy=g.galaxy, stage=int(g.mauve_infall_stage))
    profiles, annuli = [], []
    for key, values, edges, window in [
        ("radius_re", radius, np.arange(0,2.01,.25), (density>=7.25)&(density<9.25)),
        ("log_sigma_star", density, np.arange(5,11.01,.25), radius<2)
    ]:
        for lo, hi in zip(edges[:-1],edges[1:]):
            choose = (values>=lo)&(values<hi)&window
            count = int(choose.sum())
            supported = count>=50 if key=="radius_re" else np.unique(density[choose]).size>=50
            n_sf = int(sf[choose].sum())
            weights = np.bincount(group[choose[ok]], minlength=len(n))
            if key=="radius_re":
                annuli.append(weights)
            n_chem = int(weights.sum())
            assert n_chem==ok[choose].sum()
            profiles.append(dict(**meta, variable=key, left=lo, right=hi, center=(lo+hi)/2,
                                 eligible=supported, n_usable=count, n_sf=n_sf, n_chem=n_chem,
                                 f_sf=n_sf/count if count else np.nan,
                                 f_chem=n_chem/count if count else np.nan,
                                 bins=(weights>0).sum(), n_eff=(weights/area).sum()))
    d["n_annuli"] = np.array(annuli).T
    d["n_profile"] = d["n_annuli"].sum(axis=1)
    assert (d["n_profile"]<=n).all() and n.sum()==ok.sum()
    def pct(arr, q):
        return np.percentile(arr, q) if len(arr) else np.nan
    row = dict(**meta,cube=g.notebook_product_id,inclination=g.inclination_deg,re_kpc=g.a_re_kpc,
               mass_global=g.logMstar,logMHI=g.logMHI,logMH2=g.logMH2,logSFR=g.logSFR,
               n_usable=len(ii),n_sf=sf.sum(),n_six=six.sum(),n_strict=strict.sum(),
               n_chem=n.sum(),n_d16=n[np.isfinite(d["d16"])].sum(),
               f_sf=sf.mean(),f_chem=ok.mean(),bins=len(n),beams=n.sum()/(2*np.pi*(FWHM/PIXEL/SIGMA2FWHM)**2),
               n_eff=d["n_eff"].sum(),n_eff_08=(n/bin_area(total,variance,.8)).sum(),
               n_eff_12=(n/bin_area(total,variance,1.2)).sum(),
               fwhm_pc=pct(d["fwhm_pc"],50),fwhm_p90_pc=pct(d["fwhm_pc"],90),
               sf_r90=pct(radius[sf],90),r10=pct(radius[ok],10),r50=pct(radius[ok],50),
               r90=pct(radius[ok],90),ez_median=pct(d["ez"],50),ez_p84=pct(d["ez"],84),
               ez_p16=pct(d["ez"],16),esfr_median=pct(d["esfr"],50),
               cov_err_median=pct(d["cov_z_sfr"],50),n_profile=d["n_profile"].sum())
    return row, profiles, d


def average_profiles(profiles):
    rows = []
    for stage, gp in profiles.groupby("stage"):
        galaxies = sorted(gp.galaxy.unique())
        rng = np.random.default_rng(42+100000*(stage-1))
        draws = rng.integers(0,len(galaxies),(10000,len(galaxies)))
        for (name,left), p in gp.groupby(["variable","left"]):
            p = p.set_index("galaxy").loc[galaxies]
            good = p.loc[p.eligible]
            vals = p.f_chem.where(p.eligible).to_numpy()[draws]
            counts = np.isfinite(vals).sum(axis=1)
            finite = counts>0
            mean = np.nansum(vals[finite],axis=1)/counts[finite]
            low,high = np.percentile(mean,[16,84]) if len(mean) else (np.nan, np.nan)
            rows.append(dict(stage=stage,variable=name,left=left,right=left+.25,center=left+.125,
                             n_gal=len(good),f_sf=good.f_sf.mean(),f_chem=good.f_chem.mean(),
                             f_chem_p16=low,f_chem_p84=high,n_gal_10=(good.n_eff>=10).sum(),
                             n_gal_any=(good.n_chem>0).sum()))
    return pd.DataFrame(rows)


def notebook_match(notebook, rows, summary):
    # Read cached tabular output only. Never execute the source notebook.
    cells = json.loads(notebook.read_text())["cells"]
    def table(cell, position):
        obj = cells[cell]["outputs"][position]["data"]["application/vnd.microsoft.datawrangler.viewer.v0+json"]
        return pd.DataFrame(obj["rows"],columns=[x["name"] for x in obj["columns"]])
    saved = table(2,2).set_index("galaxy")
    fresh = rows.set_index("galaxy").loc[saved.index]
    assert len(saved)==len(rows)==30
    assert np.array_equal(fresh[["stage","n_usable","n_sf"]],saved[["stage","usable","SF"]].astype(int))
    subset = table(27,0)  # the viewer caches only the first 50 of 96 rows
    check = summary.set_index(["stage","variable","left"])
    for p in subset.itertuples():
        r = check.loc[(int(p.stage),p.variable,float(p.left))]
        assert r.n_gal==int(p.N_gal_contributing)
        assert np.isclose(r.f_sf,float(p.f_SF) if p.f_SF is not None else np.nan,equal_nan=True)
    print(f"Verified {len(saved)} galaxy rows and {len(subset)} saved SF profile rows.")


def run(further, cache):
    notebook = further / "20261021_plot_paper_2.ipynb"
    master = further / "mauve_master_wiki_newclass.fits"
    geometry = further / "MAUVE_effective_radii.csv"
    pair = further / "NGC4567_8_photometric_segmentation_7000.fits"
    root = further / "v3tk_v7.6.8_7000"
    with fits.open(master,mode="readonly") as h:
        catalog = pd.DataFrame([{k:r[k] for k in h[1].columns.names} for r in h[1].data])
    geom = pd.read_csv(geometry).merge(catalog,left_on="galaxy",right_on="Galaxy",validate="one_to_one")
    assert len(geom)==len(catalog)==40 and (geom.mauve_infall_stage==geom["class"]).all()
    sample = geom[geom.inclination_deg<80].sort_values("galaxy")
    assert sample.mauve_infall_stage.value_counts().sort_index().tolist()==[9,5,16]
    assert sample.notebook_product_id.nunique()==29
    cache.mkdir(parents=True,exist_ok=True)
    TABLES.mkdir(exist_ok=True)
    rows, profiles, manifest, pair_ids = [], [], [], []
    def register(cube,kind,path):
        stat = path.stat()
        updated = datetime.fromtimestamp(stat.st_mtime,tz=timezone.utc).isoformat()
        manifest.append(dict(cube=cube,kind=kind,path=path.relative_to(further).as_posix(),
                             bytes=stat.st_size,mtime_utc=updated))
    for path in (master,geometry,notebook,pair,further/"paper1.tex",further/"paper2.tex",further/"SFR+Z.py"):
        register("all","reference",path)
    for g in sample.itertuples():
        cube = g.notebook_product_id
        files = {k:product(root,cube,v) for k,v in PRODUCTS.items()}
        for kind,path in files.items():
            register(cube,kind,path)
        row, group, d = extract(g,files,pair)
        if g.galaxy in PAIR:
            pair_ids.append(d["id"])
        # Reproducible fingerprint of the actual selected arrays, not the FITS container.
        digest = hashlib.sha256()
        for key,array in sorted(d.items()):
            digest.update(key.encode()+np.ascontiguousarray(array).tobytes())
        row["selected_sha256"] = digest.hexdigest()
        np.savez(cache/(g.galaxy+".npz"),**d)
        print(g.galaxy,row["n_sf"],row["n_chem"],row["bins"],flush=True)
        rows.append(row)
        profiles.extend(group)
    common_ids = np.intersect1d(*pair_ids)
    print("Shared selected IDs between components:",len(common_ids))
    assert not common_ids.size
    frame = pd.DataFrame(rows)
    detail = pd.DataFrame(profiles)
    stage = average_profiles(detail)
    notebook_match(notebook,frame,stage)
    earlier = pd.read_csv(ROOT.parent/"assets/20261222_muse_estimator/muse_support.csv")
    assert np.array_equal(earlier.set_index("galaxy").loc[frame.galaxy,"six"],frame.n_six)
    for name,data in [("inputs",pd.DataFrame(manifest).drop_duplicates()),("coverage",frame),
                      ("coverage_galaxy_profiles",detail),("coverage_profiles",stage)]:
        data.to_csv(TABLES/(name+".csv"), index=False, float_format="%.12g")
    print(frame[["n_usable","n_sf","n_six","n_strict","n_chem","n_d16","bins"]].sum())
    print(frame.groupby("stage")[["r90","bins","n_eff","ez_median","fwhm_pc","f_chem"]].median())


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--further",type=Path,default=FURTHER)
    ap.add_argument("--bins",type=Path,required=True,help="Disposable bin-catalogue directory")
    args = ap.parse_args()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        run(args.further,args.bins)
