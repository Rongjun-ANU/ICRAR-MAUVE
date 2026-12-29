"""Optical support inside CO beams. Read-only, no flux or mass recalibration."""
from pathlib import Path
from csv import DictReader, DictWriter
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales

OUT = Path(__file__).resolve().parent
BATHTUB = OUT.parents[2]
ICRAR = BATHTUB.parents[1]
ARCHIVE = BATHTUB / "direction1_consolidation/tables"


def readrows(table):
    with (ARCHIVE/table).open() as stream:
        return list(DictReader(stream))


def compare_wcs(ref, other, shape):
    ny, nx = shape
    x, y = [0,nx-1,0,nx-1], [0,0,ny-1,ny-1]
    sep = ref.pixel_to_world(x,y).separation(other.pixel_to_world(x,y))
    assert np.all(sep.arcsec < .05)


def support(galaxy):
    files = {r["kind"]:ICRAR/"further"/r["path"] for r in readrows("inputs.csv")
             if r["cube"] == galaxy}
    mass, header = fits.getdata(files["mass"], "LOGMASS_SURFACE_DENSITY", header=True)
    wcs = WCS(header).celestial
    sn, header = fits.getdata(files["sfh"], "SNR_POSTFIT", header=True)
    compare_wcs(wcs, WCS(header).celestial, mass.shape)
    ew, header = fits.getdata(files["ew"], "PROXY_EWHA", header=True)
    compare_wcs(wcs, WCS(header).celestial, mass.shape)
    use = fits.getdata(files["mask"], "MASKFILE")["MASK"].reshape(mass.shape)==0
    use &= np.isfinite(mass) & np.isfinite(sn) & (sn > 25)
    with fits.open(files["gas"], mode="readonly", memmap=True) as h:
        assert (h[0].header["CUT_SN"], h[0].header["NOISE"], h[0].header["DIST_MPC"]) == (3,20,16.5)
        assert h[0].header["DUSTLAW"].lower() == "calzetti" and h[0].header["BPTMODE"].lower()=="both"
        compare_wcs(wcs, WCS(h["BIN_ID"].header).celestial, mass.shape)
        def data(key):
            assert h[key].shape == mass.shape
            return h[key].data
        use &= np.isfinite(data("BIN_ID"))
        sig2 = data("HA6562_SIGMA")**2 - data("HA6562_SIGMA_CORR")**2
        chem = use & (sig2>0) & (sig2<45**2) & np.isfinite(ew) & (ew>6)
        chem &= np.isfinite(data("LOGSFR_SURFACE_DENSITY_HII"))
        chem &= (data("NII_BPT")==1) & (data("SII_BPT")==1)
        lines = ("HA6562", "HB4861", "OIII5006", "NII6583", "SII6716", "SII6730")
        for l in lines:
            flux, error, corr = (data(l+s) for s in ("_FLUX","_FLUX_ERR","_FLUX_CORR"))
            chem &= np.isfinite(flux) & np.isfinite(error) & np.isfinite(corr)
            chem &= (error>0) & (flux>=20) & (flux>=3*error) & (corr>0)
        chem &= np.isfinite(data("O_H_O3N2_M13_HII"))
        ha, hb, o3, n2 = [data(l+"_FLUX_CORR")[chem] for l in lines[:4]]
        index = np.log10(o3/hb/(n2/ha))
        assert np.all((index>=-1.1) & (index<=1.7))
        np.testing.assert_allclose(data("O_H_O3N2_M13_HII")[chem],8.533-.214*index,atol=1e-10,rtol=0)
    ref = next(r for r in readrows("coverage.csv") if r["galaxy"]==galaxy)
    assert (use.sum(),chem.sum()) == (int(ref["n_usable"]),int(ref["n_chem"]))
    return use, chem, wcs


points, totals = [], []
for galaxy in ("IC3392", "NGC4654"):
    g = galaxy.lower()
    maps = ICRAR/"CO/products_v0.3"/g
    (co,h),(err,he) = [fits.getdata(maps/f"{g}_7m+tp_co21_9as_strict_{m}.fits",
                                    header=True) for m in ("mom0","emom0")]
    assert co.shape==err.shape
    assert h["BUNIT"]==he["BUNIT"]=="K km s-1"
    assert h["BMAJ"]==h["BMIN"]==he["BMAJ"]==he["BMIN"]
    assert h["TELESCOP"]=="ALMA" and h["RESTFRQ"]==230538000000
    cw = WCS(h).celestial
    compare_wcs(cw, WCS(he).celestial, co.shape)
    use, chem, mw = support(galaxy)
    fwhm = h["BMAJ"]*3600
    cscale = proj_plane_pixel_scales(cw)*3600
    np.testing.assert_allclose(cscale,2.)
    np.testing.assert_allclose(proj_plane_pixel_scales(mw)*3600,.2)
    stride = int(np.ceil(fwhm/min(cscale)))
    # Take the zero-based pixel n//2 on each axis as the anchor.
    y,x = np.meshgrid(*(np.arange((n//2)%stride,n,stride) for n in co.shape), indexing="ij")
    y, x = y.ravel(), x.ravel()
    xx,yy = mw.world_to_pixel(cw.pixel_to_world(x,y))
    sigma = fwhm/(.2*np.sqrt(8*np.log(2)))
    start = len(points)
    for i,j,xc,yc in zip(x,y,xx,yy):
        def cut(center,n):
            return slice(max(0,int(np.floor(center-5*sigma))),
                         max(0,min(n,int(np.ceil(center+5*sigma))+1)))
        sub = (cut(yc,use.shape[0]),cut(xc,use.shape[1]))
        v,u = np.ogrid[sub]
        r2 = ((u-xc)**2+(v-yc)**2)/sigma**2
        weight = np.where(r2<=25,np.exp(-r2/2),0)/(2*np.pi*sigma**2)
        usable = np.sum(weight*use[sub])
        strict = np.sum(weight*chem[sub])
        assert 0 <= strict <= usable <= 1+1.e-6
        detect = bool(np.isfinite(err[j,i]) and err[j,i]>0 and
                      np.isfinite(co[j,i]) and co[j,i]>=3*err[j,i])
        points.append(dict(galaxy=galaxy,co_x=i,co_y=j,I21=co[j,i],error=err[j,i],
                           detected=int(detect),usable=usable,strict=strict))
    grid = points[start:]
    eligible = [p for p in grid if p["usable"]>=.9]
    detected = [p for p in eligible if p["detected"]]
    totals.append(dict(galaxy=galaxy,beam_arcsec=fwhm,beam_pc=fwhm*np.pi/648000*16.5e6,
                       grid_step_arcsec=stride*cscale[0],grid=len(grid),usable90=len(eligible),
                       detected=len(detected),positive=sum(p["strict"]>0 for p in detected),
                       strict50=sum(p["strict"]>=.5 for p in detected),
                       strict90=sum(p["strict"]>=.9 for p in detected),
                       median_strict=np.median([p["strict"] for p in detected]) if detected else "",
                       muse_usable=use.sum(),muse_strict=chem.sum()))
    print(totals[-1])

for name, table in [("beam_grid", points), ("support", totals)]:
    with (OUT/f"{name}.csv").open("w", newline="") as writer:
        data = DictWriter(writer,fieldnames=table[0])
        data.writeheader()
        data.writerows(table)
