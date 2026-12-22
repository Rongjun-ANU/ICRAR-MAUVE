"""Read-only test of line availability and the illustrative spectral family.

Pass the further directory containing MAUVE_effective_radii.csv and the current
v3tk_v7.6.8_7000 products. No FITS files are written. Counts are native spaxels
for coverage only. They are not independent spectra or a metallicity catalogue.
"""
from pathlib import Path
import csv
import argparse
import warnings
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from muse_estimator import example_invariant_region

LINES=("HA6562","HB4861","NII6583","SII6716","SII6730","OIII5006","OI6300")
PAIR={"NGC4567":1,"NGC4568":2}
RATIO_EDGES=np.linspace(0.,3.4,171)       # linear, unnormalised S2/N2
PRODUCT_EDGES=np.linspace(-1.5,2.625,166) # log10 of relative N2*O3


def find_product(root, product, endings):
    for suffix in ("","_SFH16"):
        directory=root/(product+suffix)
        if not directory.is_dir():
            continue
        found={f.name.lower():f for f in directory.iterdir() if f.is_file()}
        for prefix in (product,product+suffix):
            for end in endings:
                for ext in (".fits",".fits.gz"):
                    name=(prefix+"_"+end+ext).lower()
                    if name in found:
                        return found[name]
    raise FileNotFoundError((product,endings))


def read_map(path, key):
    with fits.open(path,mode="readonly",memmap=True) as h:
        return np.array(h[key].data,dtype=float),h[key].header.copy()


def check_wcs(header, other, shape):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",FITSFixedWarning)
        first,second=WCS(header).celestial,WCS(other).celestial
    if not first.has_celestial or not second.has_celestial:
        raise ValueError("Missing celestial WCS")
    ny,nx=shape
    x=[0,nx-1,0,nx-1,(nx-1)/2]
    y=[0,0,ny-1,ny-1,(ny-1)/2]
    sep=first.pixel_to_world(x,y).separation(second.pixel_to_world(x,y)).arcsec
    if not np.isfinite(sep).all() or sep.max()>.05:
        raise ValueError("WCS mismatch")


def read_product(further, product, galaxies):
    root=further/"v3tk_v7.6.8_7000"
    def path(*ends):
        return find_product(root,product,ends)
    mass,ref=read_map(path("spatial_binning_maps_further"),"LOGMASS_SURFACE_DENSITY")
    def other_map(file,key):
        data,hdr=read_map(file,key)
        assert data.shape==mass.shape
        check_wcs(ref,hdr,mass.shape)
        return data
    ew=other_map(path("proxy_EW_maps_further","proxy_EW_maps"),"PROXY_EWHA")
    snr=other_map(path("sfh_maps"),"SNR_POSTFIT")
    with fits.open(path("mask"),mode="readonly",memmap=True) as h:
        mask=np.asarray(h["MASKFILE"].data["MASK"]).reshape(mass.shape)==0
    valid=mask&np.isfinite(mass)&np.isfinite(snr)&(snr>25)&np.isfinite(ew)&(ew>6)
    if product=="NGC4567_8":
        labels=other_map(further/"NGC4567_8_photometric_segmentation_7000.fits",0)
        assert np.all(np.isnan(labels)|np.isin(labels,[0,1,2]))
    gas=path("gas_bin_maps_further")
    with fits.open(gas,mode="readonly",memmap=True) as h:
        hdr=h[0].header
        assert hdr["DUSTLAW"].lower()=="calzetti" and hdr["BPTMODE"].lower()=="both"
        cut,floor=hdr["CUT_SN"],hdr["NOISE"]
        assert (cut,floor)==(3,20)
        check_wcs(ref,h["BIN_ID"].header,mass.shape)
        def data(key):
            arr=h[key].data
            assert arr.shape==mass.shape
            return arr
        valid &= np.isfinite(data("BIN_ID"))&np.isfinite(data("LOGSFR_SURFACE_DENSITY_HII"))
        s2=data("HA6562_SIGMA")**2-data("HA6562_SIGMA_CORR")**2
        valid &= np.isfinite(s2)&(s2>0)&(s2<45**2)
        bins=data("BIN_ID")[valid]
        # Pair inclination offsets change finite log densities by constants only.
        full_footprint={g:(labels[valid]==PAIR[g] if product=="NGC4567_8"
                           else np.ones(valid.sum(),dtype=bool)) for g in galaxies}
        corrected=[]
        detected=[]
        high=[]
        for line in LINES:
            raw=data(line+"_FLUX")[valid]
            err=data(line+"_FLUX_ERR")[valid]
            corr=data(line+"_FLUX_CORR")[valid]
            if line=="OI6300":
                oi_finite=np.isfinite(raw)&np.isfinite(err)&(err>0)
            assert line+"_FLUX_ERR_CORR" in h
            ok=(np.isfinite(raw)&np.isfinite(err)&(err>0)&(raw>=floor)
                &np.isfinite(corr)&(corr>0))
            detected.append(ok&(raw>=cut*err))
            high.append(ok&(raw>=10*err))
            corrected.append(corr)
    base=np.logical_and.reduce(detected[:6])
    bright=np.logical_and.reduce(high[:6])
    ha,hb,n,s1,s2,o,_=(x[base] for x in corrected)
    ratios=np.stack([n/ha,(s1+s2)/ha,o/hb],axis=-1)
    relative,product_value,interval,feasible=example_invariant_region(ratios)
    unique,first,inverse=np.unique(bins[base],return_index=True,return_inverse=True)
    # Do not assume repeated spatial bins are independent. Check the assignment.
    assert np.array_equal(feasible[first][inverse],feasible)
    assert np.array_equal(detected[-1][base][first][inverse],detected[-1][base])
    result=[]
    hist=np.zeros((len(RATIO_EDGES)-1,len(PRODUCT_EDGES)-1),dtype=int)
    for galaxy,selected in full_footprint.items():
        which=selected[base]
        strong=which&bright[base]
        oi=which&detected[-1][base]
        row=dict(galaxy=galaxy,cube=product,selected=int(selected.sum()),six=int(which.sum()),
                 with_oi=int(oi.sum()),s2_n2_interval=int(np.sum(which&interval)),
                 in_example_family=int(np.sum(which&feasible)),six_sn10=int(strong.sum()),
                 in_example_family_sn10=int(np.sum(strong&feasible)),
                 oi_measurable=int(np.sum(which&oi_finite[base])),
                 six_bin_ids=int(np.unique(bins[base][which]).size),
                 oi_bin_ids=int(np.unique(bins[base][oi]).size),
                 family_bin_ids=int(np.unique(bins[base][which&feasible]).size))
        result.append(row)
        hist+=np.histogram2d(relative[which]*10**(-.2),np.log10(product_value[which]),
                             bins=(RATIO_EDGES,PRODUCT_EDGES))[0].astype(int)
    return result,hist


def summarise(rows):
    import collections
    print("Galaxies",len(rows),"cubes",len(set(r["cube"] for r in rows)))
    counts=collections.Counter()
    for r in rows:
        counts.update({k:int(v) for k,v in r.items() if k not in ("galaxy","cube")})
    print(dict(counts))
    for k,d in (("six","selected"),("with_oi","six"),("s2_n2_interval","six"),
                ("in_example_family","six"),("in_example_family_sn10","six_sn10")):
        fractions=np.array([int(r[k])/int(r[d]) for r in rows if int(r[d])])
        if fractions.size:
            print(k,d,"area",counts[k]/counts[d],"galaxy median, mean, min, max, n",
                  np.median(fractions),fractions.mean(),fractions.min(),fractions.max(),fractions.size)


def scan(further, destination):
    groups={}
    with (further/"MAUVE_effective_radii.csv").open() as stream:
        for row in csv.DictReader(stream):
            inc=float(row["inclination_deg"])
            if np.isfinite(inc) and inc<80:
                groups.setdefault(row["notebook_product_id"],[]).append(row["galaxy"])
    rows=[]
    grid=np.zeros((len(RATIO_EDGES)-1,len(PRODUCT_EDGES)-1),dtype=int)
    for name,galaxies in sorted(groups.items()):
        measured,hist=read_product(further,name,galaxies)
        rows.extend(measured)
        grid+=hist
        print(name,[(r["selected"],r["six"],r["with_oi"]) for r in measured],flush=True)
    assert len(rows)==len({r["galaxy"] for r in rows})
    summarise(rows)
    print("Histogrammed",grid.sum(),"outside grid",sum(r["six"] for r in rows)-grid.sum())
    destination.mkdir(exist_ok=True,parents=True)
    with (destination/"muse_support.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    np.savetxt(destination/"ratio_histogram.csv",grid,fmt="%d",delimiter=",")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("further",type=Path)
    parser.add_argument("destination",type=Path)
    args=parser.parse_args()
    scan(args.further,args.destination)
