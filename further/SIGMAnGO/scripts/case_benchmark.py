"""Bounded NGC4501 JY22 replay using inherited 7000 Å line maps only."""

from hashlib import sha256
import json
from pathlib import Path
import resource
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from astropy.io import fits
import numpy as np

from sigmango.geometry import check_grid
from sigmango.io.inputs import CHECKOUT
from sigmango.io.provenance import digest
from sigmango.models import jy22
from sigmango.models.inputs import BinSpectra, LINE_NAMES, _extract, input_mask
from sigmango.nebular.lines import bin_mean, spatial_bins, spatial_keep

from . import survey_catalogue as survey

LIMIT = 64


def read(path):
    with np.load(path, allow_pickle=False) as arrays:
        return dict(arrays)


def write(path, arrays):
    with path.open("xb") as stream:
        np.savez(stream, **arrays)


def equivalent(expected, actual):
    if set(expected) != set(actual):
        raise ValueError("Different restart fields")
    for key, a in expected.items():
        b = actual[key]
        if (a.shape, a.dtype, a.tobytes()) != (b.shape, b.dtype, b.tobytes()):
            raise ValueError(f"Different restart data in {key}")


def extract(folder):
    paths = survey.files("NGC4501")
    bins, grid = spatial_bins(paths["mass"])
    keep = spatial_keep(paths["mask"], bins, grid)
    with fits.open(paths["gas"], mode="denywrite") as gas:
        def line(key):
            h = gas[key]
            check_grid(h.header, grid)
            if h.header.get("BUNIT", "").strip():
                raise ValueError("Recheck inherited NGC4501 line units")
            return bin_mean(h.data, bins, preserve_missing=True)

        pairs = {k: (line(k + "_FLUX"), line(k + "_FLUX_ERR")) for k in LINE_NAMES}
        eligible = input_mask(pairs, keep)
        batch = _extract(bins, pairs, eligible, np.zeros_like(keep))
    n = len(batch.spectra.bin_ids)
    if n < LIMIT:
        raise ValueError("Insufficient bins for the fixed NGC4501 pilot")
    sample = batch.spectra.take(np.linspace(0, n - 1, LIMIT, dtype=int))
    path = folder / "input.npz"
    write(path, vars(sample))
    return dict(shape=list(bins.shape), unique_bins=int(np.unique(bins[keep]).size),
                eligible_bins=n, eligible_pixels=int(eligible.sum()), sample_ids=sample.bin_ids.tolist(),
                input_sha256=digest(path), gas_bytes=paths["gas"].stat().st_size)


def worker(folder, stage):
    start = perf_counter()
    if stage == "extract":
        result = extract(folder)
    else:
        sample = BinSpectra(**read(folder / "input.npz"))
        span = {"full": slice(None), "first": slice(None, LIMIT//2), "resume": slice(LIMIT//2, None)}[stage]
        # Each row is one observed bin. The adapter does no spatial broadcasting here.
        fit = jy22.fit_integrated(sample.take(span))
        if fit.failures or not fit.results["valid"].all():
            raise ValueError("Numerical JY22 failure during timing")
        values = dict(bin_ids=fit.bin_ids, ratios=fit.ratios, covariances=fit.covariances, **fit.results)
        if stage == "resume":
            before = read(folder / "first.npz")
            values = {k: np.concatenate((before[k], v)) for k, v in values.items()}
        path = folder / (stage + ".npz")
        write(path, values)
        result = dict(output_bytes=path.stat().st_size, output_sha256=digest(path),
                      computed_bins=len(fit.bin_ids), fit_ok=int(fit.results["fit_ok"].sum()))
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result.update(elapsed_s=perf_counter() - start, peak_rss_bytes=rss if sys.platform == "darwin" else rss * 1024)
    return result


def benchmark():
    """Run the two halves in separate processes, reopening only a verified prefix."""
    with TemporaryDirectory(prefix="P72-jy22-") as name:
        folder = Path(name)
        stages = {}
        for stage in ("extract", "full", "first", "resume"):
            if stage != "extract" and digest(folder / "input.npz") != stages["extract"]["input_sha256"]:
                raise ValueError("Changed model input")
            if stage == "resume" and digest(folder / "first.npz") != stages["first"]["output_sha256"]:
                raise ValueError("Changed restart prefix")
            start = perf_counter()
            cmd = [sys.executable, "-B", "-m", "scripts.case_benchmark", name, stage]
            out = subprocess.check_output(cmd, text=True, cwd=CHECKOUT)
            stages[stage] = dict(json.loads(out), wall_s=perf_counter() - start)
        full, resumed = (read(folder / (k + ".npz")) for k in ("full", "resume"))
        equivalent(full, resumed)
        if (full["bin_ids"].tolist() != stages["extract"]["sample_ids"]
                or set(full) != {"bin_ids", "ratios", "covariances", *jy22.IMAGES}):
            raise ValueError("Incomplete NGC4501 sample")
        return dict(stages=stages, model="JY22", grid=jy22.GRID_SHA256, lines=list(LINE_NAMES),
                    fields={k: sha256(v.tobytes()).hexdigest() for k, v in full.items()},
                    restart="exact", scope="64 inherited BINIDs only, no native build or survey timing")


if __name__ == "__main__":
    print(json.dumps(worker(Path(sys.argv[1]), sys.argv[2]), allow_nan=False))
