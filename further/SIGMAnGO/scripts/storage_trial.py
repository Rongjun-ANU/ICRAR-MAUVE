"""Disposable IC3392 P8 experiments. No changes to the product reader."""
import gzip
import json
from pathlib import Path
import shutil
import sys
from time import perf_counter

from astropy.io import fits
import numpy as np

from sigmango.geometry import check_grid
from sigmango.io.provenance import digest
from sigmango.models import jy22
from sigmango.nebular.lines import spatial_bins

FIELDS = [v for k, v in jy22.IMAGES.items() if k not in jy22.INTEGERS]
RUN = "P525-IC3392-20261215-v1"


def same(a, b):
    if a.dtype != b.dtype or a.shape != b.shape or a.tobytes() != b.tobytes():
        raise ValueError("Inexact reconstruction")


def encode(a, bins, ids):
    ok = ~np.isnan(a)
    if np.any(ok & ~(bins >= 0)):
        raise ValueError("Missing BINID")
    rows = np.searchsorted(ids, bins[ok])
    values = np.full(ids.size, np.nan, dtype=a.dtype)
    values[rows] = a[ok]
    same(a[ok], values[rows])
    return values, np.packbits(ok)


def decode(hdus, field):
    bins = hdus["BINID"].data
    records = hdus["MODEL_RESULTS"].data
    ok = np.unpackbits(hdus["SUPPORT"].data[FIELDS.index(field)], count=bins.size)
    ok = ok.reshape(bins.shape).astype(bool)
    out = np.full(bins.shape, np.nan, dtype=records[field].dtype)
    out[ok] = records[field][np.searchsorted(records["BINID"], bins[ok])]
    return out


def build(source, spatial, target):
    bins, grid = spatial_bins(spatial)
    ids = np.unique(bins[bins >= 0]).astype(np.int64)
    stats = {}
    columns = [fits.Column(name="BINID", format="K", array=ids)]
    support = []
    with fits.open(source, mode="denywrite") as hdus:
        for key in FIELDS:
            h = hdus[key]
            check_grid(h.header, grid)
            values, mask = encode(h.data, bins, ids)
            columns.append(fits.Column(name=key, format="D", array=values, unit=h.header["BUNIT"]))
            support.append(mask)
            stats[key] = dict(pixels=int(np.sum(~np.isnan(h.data))), bins=int(np.sum(~np.isnan(values))))
        table = fits.BinTableHDU.from_columns(columns, name="MODEL_RESULTS")
        table.header["RUNID"] = RUN
        table.header["MAPSHA"] = digest(spatial)
        table.header["GASSHA"] = digest(source)
        retained = [h.copy() for h in hdus if h.name not in FIELDS]
        fits.HDUList(retained + [fits.ImageHDU(bins, name="BINID"),
            fits.ImageHDU(np.stack(support), name="SUPPORT"), table]).writeto(target, checksum=True)
    return stats


def query(path, table, identifier, region):
    with fits.open(path, mode="denywrite") as f:
        field = FIELDS[0]
        if region:
            a = decode(f, field) if table else f[field].data
            return np.where(f["SF"].data.astype(bool), a, np.nan)
        if table:
            rows = f["MODEL_RESULTS"].data
            return rows[field][rows["BINID"] == identifier]
        return f[field].data


def trial(root, folder):
    source = root/"work/builds"/RUN/"v3tk_v7.6.8_7000_SIGMAnGO/IC3392/IC3392_gas.fits"
    spatial = root/"ngist/v3tk_v7.6.8_7000/IC3392/IC3392_spatial_binning_maps.fits"
    original, candidate, compressed = [folder/n for n in ("image.fits", "table.fits", "image.fits.gz")]
    with source.open("rb") as src, original.open("xb") as dst:
        shutil.copyfileobj(src, dst)
    if digest(original) != digest(source):
        raise ValueError("Copy mismatch")
    start = perf_counter()
    stats = build(original, spatial, candidate)
    build_s = perf_counter()-start
    start = perf_counter()
    with original.open("rb") as src, gzip.open(compressed, "xb", compresslevel=6) as dst:
        shutil.copyfileobj(src, dst)
    gzip_s = perf_counter()-start
    with gzip.open(compressed) as src, original.open("rb") as ref:
        if src.read() != ref.read():
            raise ValueError("Lossy compression")
    with fits.open(original) as f, fits.open(candidate) as g:
        for h in f:
            if h.data is not None:
                same(h.data, decode(g,h.name) if h.name in FIELDS else g[h.name].data)
        bins = g["BINID"].data.copy()
        identifier = bins[np.isfinite(f[FIELDS[0]].data)][0]
        count = len(f)
    timings = {}
    for region in (False, True):
        for path in (original, candidate, compressed):
            times = []
            for _ in range(3):
                start = perf_counter()
                result = query(path, path == candidate, identifier, region)
                if not region and path != candidate:
                    sample = result[bins == identifier]
                    result = sample[~np.isnan(sample)][:1]
                times.append(perf_counter()-start)
                if path == original:
                    expected = result
                else:
                    same(expected, result)
            timings[path.name + ("_sf" if region else "_bin")] = times
    return dict(fields=stats, hdus=count, seconds=timings, bin=int(identifier),
                table_s=build_s, gzip_s=gzip_s, source=digest(original), spatial=digest(spatial),
                sizes={p.name:p.stat().st_size for p in (original,candidate,compressed)})


if __name__ == "__main__":
    print(json.dumps(trial(*map(Path, sys.argv[1:]))))
