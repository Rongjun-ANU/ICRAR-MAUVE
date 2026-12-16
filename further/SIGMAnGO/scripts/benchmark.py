"""P8 read-only gas map benchmark. Run one file per fresh process."""
from hashlib import sha256
import json
from pathlib import Path
import resource
import sys
from time import perf_counter

from astropy.io import fits
import numpy as np


def timed_read(path, key):
    start = perf_counter()
    checksum = sha256()
    count = 0
    with fits.open(path, mode="denywrite", memmap=False) as hdus:
        for h in ([hdus[key]] if key else hdus):
            if h.data is not None:
                checksum.update(np.ascontiguousarray(h.data).view(np.uint8))
                count += 1
                del h.data
    return dict(seconds=perf_counter()-start, layers=count, sha256=checksum.hexdigest())


def measure(path, key):
    start = perf_counter()
    rows = [timed_read(path, key) for _ in range(2)]
    if rows[0]["sha256"] != rows[1]["sha256"]:
        raise ValueError("Unstable read")
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return dict(file=path.name, bytes=path.stat().st_size, key=key or "ALL",
                reads=rows, wall_s=perf_counter()-start, scratch_bytes=0,
                peak_bytes=rss if sys.platform == "darwin" else rss*1024)


if __name__ == "__main__":
    print(json.dumps(measure(Path(sys.argv[1]), sys.argv[2])))
