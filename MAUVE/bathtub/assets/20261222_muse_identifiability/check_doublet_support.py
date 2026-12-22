"""Read the same six-line area as note 6. Count density floors and OI coverage.

No line ratios or densities are fitted here. The table reports native spaxels
and distinct (galaxy, gas bin) pairs. The latter may still be correlated.
"""
from pathlib import Path
import argparse
import csv
import sys
import numpy as np
from astropy.io import fits

PREVIOUS=Path(__file__).resolve().parents[1]/"20261222_muse_estimator"
sys.path.insert(0,str(PREVIOUS))
from check_muse_support import PAIR, LINES, find_product, read_map, check_wcs


def count_cube(further,cube,galaxies,threshold):
    root=further/"v3tk_v7.6.8_7000"
    def path(*ends):
        return find_product(root,cube,ends)

    mass,header=read_map(path("spatial_binning_maps_further"),"LOGMASS_SURFACE_DENSITY")
    def aligned(name,hdu):
        array,hdr=read_map(name,hdu)
        assert array.shape==mass.shape
        check_wcs(header,hdr,array.shape)
        return array

    ew=aligned(path("proxy_EW_maps_further","proxy_EW_maps"),"PROXY_EWHA")
    snr=aligned(path("sfh_maps"),"SNR_POSTFIT")
    with fits.open(path("mask"),mode="readonly") as h:
        good=np.array(h["MASKFILE"].data["MASK"]).reshape(mass.shape)==0
    good&=np.isfinite(mass)&np.isfinite(ew)&(ew>6)&np.isfinite(snr)&(snr>25)
    if cube=="NGC4567_8":
        pair=aligned(further/"NGC4567_8_photometric_segmentation_7000.fits",0)
    with fits.open(path("gas_bin_maps_further"),mode="readonly",memmap=True) as h:
        hdr=h[0].header
        assert hdr["CUT_SN"]==3 and hdr["NOISE"]==20
        assert hdr["BPTMODE"].strip().lower()=="both" and hdr["DUSTLAW"].strip().lower()=="calzetti"
        check_wcs(header,h["BIN_ID"].header,mass.shape)
        def data(hdu):
            arr=h[hdu].data
            assert arr.shape==mass.shape
            return arr
        good&=np.isfinite(data("BIN_ID"))&np.isfinite(data("LOGSFR_SURFACE_DENSITY_HII"))
        var=data("HA6562_SIGMA")**2-data("HA6562_SIGMA_CORR")**2
        good&=np.isfinite(var)&(var>0)&(var<45**2)
        def selected(hdu):
            return data(hdu)[good]
        def line_masks(line):
            flux=selected(line+"_FLUX")
            err=selected(line+"_FLUX_ERR")
            corrected=selected(line+"_FLUX_CORR")
            keep=np.isfinite(flux)&np.isfinite(err)&(err>0)&(flux>=20)&np.isfinite(corrected)&(corrected>0)
            return keep&(flux>=3*err),keep&(flux>=10*err)
        detections,bright=zip(*(line_masks(line) for line in LINES))
        six=np.logical_and.reduce(detections[:6])
        seven=six&detections[6]
        strong=np.logical_and.reduce(bright)
        bins=selected("BIN_ID")
        density=selected("NE_SII")
        at_floor=density==20.
        flagged=selected("NE_SII_FIXED20")==1
        red=selected("SII6730_FLUX_CORR").astype(float)
        blue=selected("SII6716_FLUX_CORR").astype(float)
        high_ratio=six&(blue>=red*threshold)
        masks={"selected":np.ones_like(six),"six":six,"with_oi":seven,"seven_sn10":strong,
               "six_at_floor":six&at_floor,"seven_at_floor":seven&at_floor,
               "seven_sn10_at_floor":strong&at_floor,"six_fixed20_flag":six&flagged,
               "six_ratio_at_or_above_limit":high_ratio,"six_invalid_density":six&~np.isfinite(density),
               "seven_invalid_density":seven&~np.isfinite(density)}
        _,first,index=np.unique(bins[six],return_index=True,return_inverse=True)
        for area in masks.values():
            assert np.array_equal(area[six][first][index],area[six])
        for galaxy in galaxies:
            part=pair[good]==PAIR[galaxy] if cube=="NGC4567_8" else np.ones_like(six)
            row={"galaxy":galaxy,"cube":cube}
            for k,mask in masks.items():
                row[k]=int(np.sum(mask&part))
                if k in ("six","with_oi","seven_sn10","six_at_floor","seven_at_floor"):
                    row[k+"_bins"]=int(np.unique(bins[mask&part]).size)
            yield row


def main(further,destination):
    groups={}
    with (further/"MAUVE_effective_radii.csv").open() as stream:
        for item in csv.DictReader(stream):
            if float(item["inclination_deg"])<80:
                groups.setdefault(item["notebook_product_id"],[]).append(item["galaxy"])
    with (PREVIOUS/"muse_support.csv").open() as stream:
        reference={r["galaxy"]:r for r in csv.DictReader(stream)}
    with np.load(next(further.glob("pyneb_sii_6716_6731_density_lookup_te8000_13000_*.npz"))) as model:
        density=model["density_grid"]
        ratio=model["ratio_grid_2d"][model["temperature_grid"]==10000][0]
        assert np.isclose(density[0],20.) and np.all(np.diff(ratio)<0)
        print("Density floor at corrected ratio",ratio[0])
        derivative=np.gradient(np.log10(ratio),np.log10(density))
        for n in (50.,100.,300.,1000.):
            print(n,"ratio",np.interp(n,density,ratio),"log slope",np.interp(n,density,derivative))
    rows=[]
    for cube,galaxies in sorted(groups.items()):
        for row in count_cube(further,cube,galaxies,ratio[0]):
            ref=reference[row["galaxy"]]
            for name,old in [("six","six"),("with_oi","with_oi"),("selected","selected"),
                             ("six_bins","six_bin_ids"),("with_oi_bins","oi_bin_ids")]:
                assert row[name]==int(ref[old]), (row["galaxy"],name,row[name],ref[old])
            rows.append(row)
    assert set(reference)=={r["galaxy"] for r in rows} and len(rows)==len(reference)
    print(len(rows),"galaxies",len(groups),"cubes. All support checks passed")
    print({k:sum(r[k] for r in rows) for k in rows[0] if k not in {"galaxy","cube"}})
    destination.parent.mkdir(exist_ok=True,parents=True)
    with destination.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("further",type=Path)
    parser.add_argument("destination",type=Path)
    args=parser.parse_args()
    main(args.further,args.destination)
