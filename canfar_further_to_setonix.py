#!/usr/bin/env python3
"""Copy the MAUVE further selection directly from CANFAR to Setonix.

Examples on Setonix (Python 3.6+, standard library only)

    ~/canfar_further_to_setonix.py --dry-run
    ~/canfar_further_to_setonix.py 7000 NGC4567_8 --list
    ~/canfar_further_to_setonix.py --download normal IC3392
    ~/canfar_further_to_setonix.py --download

The default preview reads ARC directory metadata only. Both runs use regular
masks, kinematics, gas and proxy EW maps, and the three wrapper logs. For
7000, use SFH16 CONFIG, LOGFILE, maps and weights. Back up both original and
SFH16 mass maps and both mass_logs/GALID.log and mass_logs/GALID_SFH16.log.
Only project products are selected. QC logs and obsolete SFR maps are excluded.

For a download, keep the source and destination files idle. One headless
CANFAR job hashes the selected files, using temporary files in CANFAR home.
Verified matches are skipped. Different existing files are kept as .previous.*
before installing verified replacements. Rerun the same command to resume.
Renew the Setonix certificate with cadc-get-cert -u RongjunHuang if needed.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager
import hashlib
import http.client
import inspect
import json
import os
from pathlib import Path
import re
import signal
import ssl
import sys
import time
from urllib.parse import urlencode
import uuid
import xml.etree.ElementTree as ET


DEST = Path("/scratch/pawsey1308/mauve/further")
PROJECT = "projects/mauve/products"
NORMAL = "v3tk_v7.6.8"
SHORT = NORMAL + "_7000"
RUNS = {"normal": NORMAL, "8900": NORMAL, NORMAL: NORMAL, "7000": SHORT, SHORT: SHORT}
GALID = re.compile(r"(?:NGC|IC)[0-9]+(?:_[0-9]+)?")
LOGS = ("mass_logs", "sfr_logs", "proxy_ewha_logs")
SESSIONS = "/skaha/v1/session"
HOST = "ws-uv.canfar.net"
VOS = "{http://www.ivoa.net/xml/VOSpace/v2.0}"


def arguments(argv):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("-n", "--dry-run", action="store_true", help="preview live inventory (default)")
    mode.add_argument("--download", action="store_true", help="start the verified transfer on Setonix")
    parser.add_argument("--list", action="store_true", help="print each source, destination and byte count")
    # Accept the former flag for previously saved commands. The backup always
    # includes both mass maps and uses an explicit product list.
    parser.add_argument("--all-further", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--local", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--jobs", type=int, default=os.environ.get("TRANSFER_JOBS", "5"),
                        metavar="N", help="parallel file limit 1-10 (default 5)")
    parser.add_argument("selection", nargs="*", metavar="RUN_OR_GALID",
                        help="normal (8900), 7000, or both by default, followed by optional cube IDs")
    args = parser.parse_args(argv)
    if not 1 <= args.jobs <= 10:
        parser.error("--jobs or TRANSFER_JOBS must be in 1..10")
    runs, ids = set(), set()
    for item in args.selection:
        if item in RUNS:
            runs.add(RUNS[item])
        elif item == "both":
            runs.update((NORMAL, SHORT))
        elif item.endswith("_SFH16") and GALID.fullmatch(item[:-6]):
            runs.add(SHORT)
            ids.add(item[:-6])
        elif GALID.fullmatch(item):
            ids.add(item)
        else:
            parser.error("invalid run or galaxy ID: " + item)
    args.runs = sorted(runs or {NORMAL, SHORT})
    args.ids = ids
    return args


def certificate():
    pawsey = Path("/software/projects/pawsey1308") / os.environ.get("USER", "") / "cadc_home/.ssl/cadcproxy.pem"
    cert = Path(os.environ.get("CADC_CERT", str(pawsey if pawsey.is_file() else Path.home() / ".ssl/cadcproxy.pem")))
    context = ssl.create_default_context()
    context.load_cert_chain(str(cert))
    return context


class HTTPError(Exception):
    def __init__(self, method, path, status):
        self.status = status
        super().__init__("{} {} returned HTTP {}".format(method, path, status))


@contextmanager
def request(context, method, path, body=None):
    # Use ARC's direct endpoint. No arc: registry lookup or container bind is needed.
    connection = http.client.HTTPSConnection(HOST, context=context, timeout=120)
    content_type = "application/x-www-form-urlencoded" if method == "POST" else "application/octet-stream"
    try:
        connection.request(method, path, body, {"Content-Type": content_type} if body is not None else {})
        with connection.getresponse() as reply:
            if not 200 <= reply.status < 300:
                raise HTTPError(method, path, reply.status)
            yield reply
    finally:
        connection.close()


def retry(operation):
    for attempt in range(4):
        try:
            return operation()
        except (OSError, http.client.HTTPException, HTTPError) as error:
            if (isinstance(error, HTTPError) and error.status not in (408, 429, 500, 502, 503, 504)) or attempt == 3:
                raise
            print("Retrying after {}".format(error), file=sys.stderr, flush=True)
            time.sleep(3 * 2 ** attempt)


def read(context, path):
    def get():
        with request(context, "GET", path) as reply:
            return reply.read()
    return retry(get)


def listing(context, relative):
    path = "/arc/nodes/{}/{}?detail=max".format(PROJECT, relative)
    data = ET.fromstring(read(context, path))
    entries = {}
    for node in data.findall(VOS + "nodes/" + VOS + "node"):
        name = node.attrib["uri"].rsplit("/", 1)[-1]
        props = node.findall(VOS + "properties/" + VOS + "property")
        size = next((p.text for p in props if p.attrib["uri"].endswith("#length")), "-1")
        entries[name] = int(size)
    if not entries:
        raise ValueError("Empty or unreadable CANFAR directory: " + relative)
    return entries


def products(run, g, local=False):
    """Paths relative to a run. Both destinations use project log names."""
    for suffix in ("mask", "kin_maps", "gas_bin_maps_further", "proxy_EW_maps_further"):
        yield g, g + "_" + suffix + ".fits"
    sfh = g + "_SFH16" if run == SHORT else g
    for name in ("CONFIG", "LOGFILE", sfh + "_sfh_maps.fits", sfh + "_sfh_weights.fits",
                 sfh + "_spatial_binning_maps_further.fits"):
        yield sfh, name
    for log in LOGS:
        yield log, g + ".log"
    if run == SHORT:
        if not local:
            yield g, g + "_spatial_binning_maps_further.fits"
        yield "mass_logs", sfh + ".log"


def select_run(context, run, args):
    # Discover the sample from the project, including combined IDs such as NGC4567_8.
    root = listing(context, run)
    ids = sorted(args.ids or {name for name in root if GALID.fullmatch(name)})
    if not ids:
        raise ValueError("No cube IDs in " + run)
    folders = set(ids).union(LOGS)
    if run == SHORT:
        folders.update(g + "_SFH16" for g in ids)
    missing = folders.difference(root)
    if missing:
        raise ValueError("Missing folders in {}: {}".format(run, ", ".join(sorted(missing))))
    with ThreadPoolExecutor(args.jobs) as pool:
        results = pool.map(lambda folder: listing(context, run + "/" + folder), sorted(folders))
        contents = dict(zip(sorted(folders), results))
    files = {}

    def include(folder, name):
        choices = [name]
        if name.endswith(".fits"):
            if "_gas_bin_" in name:
                choices.append(name.replace("_gas_bin_", "_gas_BIN_"))
            choices += [choice + ".gz" for choice in choices]
        actual = next((s for s in choices if s in contents[folder]), name)
        relative = "/".join((run, folder, actual))
        size = contents[folder].get(actual, -1)
        if size <= 0 and folder == "mass_logs" and name.endswith("_SFH16.log"):
            # A preview can show the plan before Mass.sh has run. Never use
            # QC logs or publish an incomplete backup as a successful download.
            files[relative] = 0
            return
        if size <= 0:
            raise ValueError("Required file missing, empty or without size: " + relative)
        files[relative] = size

    for g in ids:
        for folder, name in products(run, g, args.local):
            include(folder, name)
    print("{}: {} cube IDs, {}/{} files available, {:.3f} GB".format(
        run, len(ids), sum(bool(v) for v in files.values()), len(files), sum(files.values()) / 1e9), flush=True)
    return files


def digest(path):
    before = path.stat()
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    after = path.stat()
    if (before.st_ino, before.st_size, before.st_mtime_ns) != (after.st_ino, after.st_size, after.st_mtime_ns):
        raise ValueError("File changed while hashing: " + str(path))
    return [after.st_size, h.hexdigest()]


def checksum_worker(root, names, token, output):
    # Runs inside CANFAR. The script and response live in private ARC home.
    def measure(name):
        try:
            return digest(root / name)
        except Exception as error:
            return str(error)

    with ThreadPoolExecutor(4) as pool:
        entries = dict(zip(names, pool.map(measure, names)))
    pending = output.with_suffix(".tmp")
    pending.write_text(json.dumps({"token": token, "entries": entries}))
    pending.replace(output)


def worker_source(files, token):
    # Reuse the exact same byte hashing routine on both machines.
    source = ("import hashlib, json\nfrom pathlib import Path\n"
              "from concurrent.futures import ThreadPoolExecutor\n")
    source += inspect.getsource(digest) + "\n" + inspect.getsource(checksum_worker)
    source += "\nchecksum_worker(Path('/arc/{}'), {!r}, {!r}, Path(__file__).with_suffix('.json'))\n".format(
        PROJECT, sorted(files), token)
    return source.encode("ascii")


def validate_manifest(data, files, token):
    entries = data["entries"]
    if data["token"] != token or not isinstance(entries, dict) or set(entries) != set(files):
        raise ValueError("CANFAR checksum response does not match this request")
    for name, value in entries.items():
        if (not isinstance(value, list) or len(value) != 2 or value[0] != files[name]
                or not isinstance(value[1], str) or not re.fullmatch("[0-9a-f]{64}", value[1])):
            raise ValueError("Missing or invalid CANFAR size/SHA-256 for {}: {}".format(name, value))
    return entries


def delete_temporary(context, path):
    try:
        with request(context, "DELETE", path):
            pass
    except HTTPError as error:
        if error.status != 404:
            raise


def checksums(context, files):
    token = uuid.uuid4().hex
    base = "home/RongjunHuang/.mauve_further_" + token
    cleanup = ["/arc/nodes/" + base + suffix for suffix in (".py", ".json", ".tmp")]
    # Test session access before writing the worker. Never replay a POST on timeout.
    read(context, SESSIONS)
    try:
        with request(context, "PUT", "/arc/files/" + base + ".py", worker_source(files, token)):
            pass
        form = urlencode({"type": "headless", "name": "further-" + token[:12], "cores": 4, "ram": 2,
                          "image": "images.canfar.net/skaha/astroml:latest", "cmd": "/usr/bin/env",
                          "args": "python3 /arc/" + base + ".py"})
        with request(context, "POST", SESSIONS, form.encode("ascii")) as reply:
            job = reply.read().decode("ascii").strip()
        if not re.fullmatch("[A-Za-z0-9_-]+", job):
            raise ValueError("Unexpected CANFAR session ID")
        session = SESSIONS + "/" + job
        cleanup.insert(0, session)
        print("CANFAR checksum job {} for {} files".format(job, len(files)), flush=True)
        deadline = time.monotonic() + 7200
        last = None
        while time.monotonic() < deadline:
            try:
                data = read(context, "/arc/files/" + base + ".json")
            except HTTPError as error:
                if error.status != 404:
                    raise
            else:
                return validate_manifest(json.loads(data), files, token)
            state = json.loads(read(context, session)).get("status", "unknown").lower()
            if state != last:
                print("Checksum job " + state, flush=True)
                last = state
            if state in ("failed", "terminated", "error"):
                raise RuntimeError("CANFAR checksum job " + state)
            if state in ("completed", "succeeded"):
                deadline = min(deadline, time.monotonic() + 45)
            time.sleep(10)
        raise TimeoutError("No response from CANFAR checksum job " + job)
    finally:
        failures = []
        for path in cleanup:
            try:
                retry(lambda: delete_temporary(context, path))
            except Exception as error:
                print("Could not clean up {}: {}".format(path, error), file=sys.stderr)
                failures.append(path)
        if failures and sys.exc_info()[0] is None:
            raise RuntimeError("CANFAR checksum cleanup incomplete")


def target_path(relative, destination=None):
    # All path components come from validated cube IDs and product names.
    destination = destination or DEST
    target = destination / relative
    if destination.is_symlink() or target.parent.parent.is_symlink() or target.parent.is_symlink() or target.is_symlink():
        raise ValueError("Refusing symlink in " + str(target))
    if target.exists() and not target.is_file():
        raise ValueError("Not a regular file: " + str(target))
    return target


def transfer(context, name, expected, destination=None):
    target = target_path(name, destination)
    target.parent.mkdir(parents=True, exist_ok=True)
    original = target.stat() if target.exists() else None
    if original and digest(target) == expected:
        return "matched"
    tag = uuid.uuid4().hex
    staged = target.with_name("." + target.name + ".part." + tag)

    def fetch():
        with request(context, "GET", "/arc/files/" + PROJECT + "/" + name) as response:
            with staged.open("wb") as out:
                for block in iter(lambda: response.read(8 * 1024 * 1024), b""):
                    out.write(block)
        if digest(staged) != expected:
            raise OSError("Size or SHA-256 mismatch for " + name)

    try:
        retry(fetch)
        if original is None:
            # Hard-link publication cannot clobber a concurrent writer's new file.
            os.link(str(staged), str(target))
            return "downloaded"
        current = target_path(name, destination).stat()
        if (current.st_ino, current.st_mtime_ns, current.st_size) != (
                original.st_ino, original.st_mtime_ns, original.st_size):
            raise RuntimeError("Destination changed during download: " + str(target))
        backup = target.with_name(target.name + ".previous." + tag)
        os.link(str(target), str(backup))
        print("Preserved " + str(backup), flush=True)
        staged.replace(target)
        return "replaced"
    finally:
        try:
            staged.unlink()
        except FileNotFoundError:
            pass


def download(context, manifest, jobs, destination=None):
    counts = {"matched": 0, "downloaded": 0, "replaced": 0}
    failures = []
    with ThreadPoolExecutor(jobs) as pool:
        futures = {pool.submit(transfer, context, name, check, destination): name for name, check in manifest.items()}
        try:
            for i, future in enumerate(as_completed(futures), 1):
                name = futures[future]
                try:
                    status = future.result()
                    counts[status] += 1
                    print("[{}/{}] {} {}".format(i, len(futures), status, name), flush=True)
                except Exception as error:
                    failures.append("{}: {}".format(name, error))
                    print("ERROR " + failures[-1], file=sys.stderr, flush=True)
        except KeyboardInterrupt:
            for future in futures:
                future.cancel()
            raise
    print("SHA-256 verified: {matched} matched, {downloaded} downloaded, {replaced} replaced. "
          "{} failed.".format(len(failures), **counts))
    if failures:
        print("Failed files:\n" + "\n".join(failures), file=sys.stderr)
    return int(bool(failures))


def main(argv):
    args = arguments(argv)
    destination = Path(__file__).resolve().parent / "further" if args.local else DEST
    if args.local and args.dry_run and args.ids:
        # Preserve the Mac wrappers' offline --dry-run, including upcoming logs.
        for run in args.runs:
            for g in sorted(args.ids):
                for folder, name in products(run, g, local=True):
                    path = "/".join((run, folder, name))
                    print("arc:{}/{} -> {}".format(PROJECT, path, destination / path))
        return 0
    print("Source /arc/{}\nDestination {}".format(PROJECT, destination), flush=True)
    if args.download and not (destination.parent.is_dir() and os.access(str(destination.parent), os.W_OK)):
        raise ValueError("Missing or unwritable destination parent: " + str(destination.parent))
    context = certificate()
    files = {}
    for run in args.runs:
        files.update(select_run(context, run, args))
    if args.list:
        for name, size in sorted(files.items()):
            detail = "{} bytes".format(size) if size else "MISSING"
            print("/arc/{}/{} -> {} ({})".format(PROJECT, name, destination / name, detail))
    missing = sorted(name for name, size in files.items() if not size)
    print("Selected {} files, {} available, {:,} bytes ({:.2f} GB)".format(
        len(files), len(files) - len(missing), sum(files.values()), sum(files.values()) / 1e9), flush=True)
    if missing:
        print("Waiting for {} project mass logs from ./Mass.sh 7000_SFH16:\n{}".format(
            len(missing), "\n".join(missing)), file=sys.stderr)
        if args.download:
            raise ValueError("Incomplete SFH16 logs. No transfer started.")
        print("Dry run. Transfer will wait for the missing logs.")
        return 0
    if not args.download:
        print("Dry run. Use --download on Setonix to transfer these files.")
        return 0
    for name in files:
        target_path(name, destination)
    return download(context, checksums(context, files), args.jobs, destination)


def interrupt(signum, frame):
    raise KeyboardInterrupt


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, interrupt)
    signal.signal(signal.SIGHUP, interrupt)
    try:
        sys.exit(main(sys.argv[1:]))
    except KeyboardInterrupt:
        sys.exit(130)
    except Exception as error:
        print("ERROR: {}".format(error), file=sys.stderr)
        if isinstance(error, (ssl.SSLError, FileNotFoundError)) or getattr(error, "status", 0) in (401, 403):
            print("Check your CADC certificate or run cadc-get-cert -u RongjunHuang", file=sys.stderr)
        sys.exit(1)
