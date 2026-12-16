"""Run the bounded P8 interruption and two-process checks in empty directories."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter

import psutil

from sigmango.io.provenance import digest


def check(source, target):
    target.mkdir()
    left, right = target/"left", target/"right"
    left.mkdir()
    right.mkdir()

    def worker(folder, stage):
        cmd = [sys.executable, "-B", "-m", "scripts.resume_trial", str(source), str(folder), stage]
        start = perf_counter()
        output = subprocess.check_output(cmd, text=True, env=dict(os.environ,TMPDIR=str(folder)))
        return dict(json.loads(output), start=start, end=perf_counter())

    def files(folder):
        return {p.name:digest(p) for p in folder.iterdir() if not p.name.startswith(".")}

    before = worker(left,"before")
    if files(left):
        raise ValueError("Unexpected pre-checkpoint files")
    full = worker(left,"full")
    after = worker(left,"after")
    receipts = files(left)
    if set(receipts) != {"prefix.npz","receipt"} or files(right):
        raise ValueError("Checkpoint isolation")
    available = psutil.virtual_memory().available
    cores = psutil.cpu_count(logical=False)
    if min(cores,available//(2*full["rss"])) < 2:
        raise RuntimeError("Insufficient headroom for two workers")
    with ThreadPoolExecutor(max_workers=2) as pool:
        first = pool.submit(worker,left,"resume")
        second = pool.submit(worker,right,"after")
        a,b = first.result(),second.result()
    if min(a["end"],b["end"]) <= max(a["start"],b["start"]):
        raise ValueError("No overlap")
    c = worker(right,"resume")
    if files(left) != receipts or files(right) != receipts:
        raise ValueError("Unexpected writes")
    stages = [before,full,after,a,b,c]
    if len({x["key"] for x in stages}) != 1 or len({x["result"] for x in (full,a,c)}) != 1:
        raise ValueError("Replay mismatch")
    return dict(available=available, cores=cores, stages=stages, receipts=receipts)


if __name__ == "__main__":
    print(json.dumps(check(*map(Path,sys.argv[1:]))))
