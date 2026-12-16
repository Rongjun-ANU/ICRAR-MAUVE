"""Bounded spatial pyqz prefix trial on the first six saved historical bins."""
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import resource
import sys
from time import perf_counter

import numpy as np
import scipy
import statsmodels

from sigmango import cache
from sigmango.models import compatibility, pyqz
from sigmango.io.provenance import digest

N = 6


def inputs(folder):
    with np.load(folder/"7000-inputs.npz") as d:
        order = np.argsort(d["corrected_legacy_counts"] == 0, kind="stable")[:N]
        arrays = {k:d["corrected_"+k][order] for k in ("fluxes","errors","bin_ids","pixel_counts")}
        arrays["support"] = d["corrected_rows"]
        arrays["order"] = order
        arrays["sorted_ids"] = np.sort(arrays["bin_ids"])
        arrays["lines"] = d["line_names"]
    files = compatibility._verified_files("pyqz")
    recipe = dict(model=pyqz.recipe(), python=sys.version, machine=platform.machine(),
                  numpy=np.__version__, scipy=scipy.__version__, statsmodels=statsmodels.__version__,
                  threads={k:os.getenv(k) for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS",
                                                   "VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS")},
                  sources={p.name:digest(p) for p in Path(pyqz.__file__).parent.glob("*.py")},
                  driver=digest(Path(__file__)),
                  package={k:sha256(v).hexdigest() for k,v in files.items()})
    return arrays, recipe


def snapshot(rows, failures, ids):
    engine, keys, pos, gaussian, cached = np.random.get_state()
    return dict(ids=ids[:len(rows)], failures=json.dumps(failures),
                engine=engine, keys=keys, pos=pos, gaussian=gaussian, cached=cached,
                **{k:np.array([r[k] for r in rows], dtype={"flag":"i4","valid":"i2"}.get(k,"f8"))
                   for k in pyqz.IMAGES})


def run(source, folder, stage):
    start = perf_counter()
    a, recipe = inputs(source)
    np.random.seed(pyqz.SEED)
    a["initial_keys"] = np.random.get_state()[1]
    key = cache.numerical_key(a, recipe)
    ids = a["bin_ids"]
    rows, failures = [], []
    with compatibility.model_runtime("pyqz") as runtime:
        if stage == "resume":
            saved = cache.load(folder, key)
            np.testing.assert_array_equal(saved["ids"], ids[:N//2])
            rows = [{k:saved[k][i] for k in pyqz.IMAGES} for i in range(N//2)]
            failures = json.loads(str(saved["failures"]))
            np.random.set_state(tuple(saved[k].item() if k != "keys" else saved[k]
                                      for k in ("engine","keys","pos","gaussian","cached")))
        for i in range(len(rows), N):
            f,e = a["fluxes"][i], a["errors"][i]
            data = np.array([[f[3], e[3], f[4]+f[5], np.hypot(e[4],e[5]), f[1], e[1]]])
            row, problem, _ = pyqz._spectrum(runtime, data, integrated=False)
            rows.append(row)
            if problem:
                failures.append([int(ids[i]),problem])
            if len(rows) == N//2 and stage in ("before","after"):
                if stage == "after":
                    cache.save(folder,key,snapshot(rows,failures,ids))
                return dict(stage=stage, stopped=len(rows), key=key)
    result = snapshot(rows,failures,ids)
    with np.load(source/"7000-pyqz.npz") as reference:
        for name in pyqz.IMAGES:
            expected = reference[name][:N]
            if result[name].dtype != expected.dtype or result[name].tobytes() != expected.tobytes():
                raise ValueError(name)
        np.testing.assert_array_equal(ids,reference["bin_ids"][:N])
    return dict(key=key, stage=stage, ids=ids.tolist(), failures=failures,
                result=cache.numerical_key({k:np.asarray(v) for k,v in result.items()}, {}),
                seconds=perf_counter()-start, rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                pid=os.getpid(), scratch=sum(p.stat().st_size for p in folder.iterdir() if not p.name.startswith(".")))


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])))
