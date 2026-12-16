"""Rebuild all three IC3392 mass references in isolated, new directories.

Each run uses the unmodified P0.1 Mass.py, a fixed thread count and the
P0.4 input pairing. Compare archival drift separately from repeatability.
"""

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import astropy
import astropy.units as u
import numpy as np
import yaml
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales

from .inventory import digest
from .reference_pairs import config_digest, load_selection, verified_file


SOURCE = Path(__file__).resolve().parents[1]
DRIVER_HASH = "a5af64378ba52f0e8fd2716748c0e0ee7d7a6dc206e2876a004766d14439247b"


def header_parts(hdu):
    """Keep the general HISTORY and split the wrapped ML_R provenance cards."""
    fields, metadata = defaultdict(list), {}
    key = None
    for card in hdu.header.cards:
        if hdu.name == "ML_R" and card.keyword == "HISTORY":
            item = re.match(r"ML_R (\w+)=(.*)", card.value)
            if item:
                key, value = item.groups()
                if key in metadata:
                    raise ValueError(f"Duplicate ML_R history field {key}")
                metadata[key] = value
                continue
            if key:
                metadata[key] += card.value
                continue
        key = None
        fields[card.keyword].append(card.image)
    return fields, metadata


def compare_mass(reference, candidate):
    """Compare every stored sample and report absolute residuals in native units."""
    rows, history = [], {}
    with fits.open(reference, mode="readonly", do_not_scale_image_data=True) as original, \
            fits.open(candidate, mode="readonly", do_not_scale_image_data=True) as trial:
        original.verify("exception")
        trial.verify("exception")
        for index, (a, b) in enumerate(zip(original, trial, strict=True)):
            if a.name != b.name or a.ver != b.ver or a.shape != b.shape:
                raise ValueError(f"HDU {index} has different name, version or shape")
            left, old = header_parts(a)
            right, new = header_parts(b)
            history.update({k: [old.get(k), new.get(k)] for k in sorted(old.keys() | new.keys())
                            if old.get(k) != new.get(k)})
            row = dict(index=index, name=a.name, unit=a.header.get("BUNIT"), status="empty",
                       changed_cards=[k for k in sorted(left.keys() | right.keys())
                                      if left.get(k) != right.get(k)])
            rows.append(row)
            x, y = a.data, b.data
            if x is None and y is None:
                continue
            if (x is None or y is None or x.dtype != y.dtype or x.dtype.kind not in "fiu"
                    or any(k in a.header or k in b.header for k in ("BSCALE", "BZERO", "BLANK"))):
                raise ValueError(f"Unexpected encoding at {a.name}")
            finite = np.isfinite(x) & np.isfinite(y)
            different = (x != y) | (np.signbit(x) != np.signbit(y))
            different &= ~(np.isnan(x) & np.isnan(y))
            residual = np.abs(x[finite].astype(float) - y[finite].astype(float))
            row.update(status="different" if different.any() else "exact" if finite.any() else "no_finite",
                       shared_finite=int(finite.sum()), different_finite=int((different & finite).sum()),
                       different_support=int((different & ~finite).sum()),
                       first_yx=np.argwhere(different)[0].tolist() if different.any() else None,
                       max_abs=float(residual.max()) if residual.size else None,
                       p50_p95_p99=np.percentile(residual, (50, 95, 99)).tolist() if residual.size else None,
                       identical_payload=x.tobytes() == y.tobytes())
    statuses = {row["status"] for row in rows if row["status"] != "empty"}
    return dict(exact_arrays=statuses == {"exact"},
                matching_headers=all(not row["changed_cards"] for row in rows),
                provenance_changes=history, hdus=rows)


def replay_final(archive, fresh, inclination_deg):
    """Localise arithmetic drift downstream of the archived photometry and M/L.

    Use the expression order in the frozen Mass.py. The step counts are
    diagnostics on these nonnegative IC3392 outputs, never acceptance limits.
    """
    def differences(reference, replay):
        stored = reference.astype(np.float64)
        valid = np.isfinite(stored) & np.isfinite(replay)
        x, y = stored[valid], replay[valid]
        if np.signbit(x).any() or np.signbit(y).any():
            raise ValueError("Step counts require nonnegative IC3392 values")
        steps = np.abs(x.view(np.int64) - y.view(np.int64))
        same = (stored == replay) | (np.isnan(stored) & np.isnan(replay))
        return dict(shared_finite=int(valid.sum()), different_finite=int((steps != 0).sum()),
                    different_support=int((~same & ~valid).sum()),
                    max_steps=int(steps.max()) if steps.size else None)

    with fits.open(archive) as src, fits.open(fresh) as result:
        mag = src["MAGNITUDE_R"].data.astype(np.float64)
        mag_err = src["MAGNITUDE_R_ERR"].data.astype(np.float64)
        flux = 10 ** ((22.5 - mag) / 2.5)
        distmod = 5 * np.log10((16.5 * u.Mpc).to(u.pc).value / 10)
        mass = 10 ** (-.4 * (mag - distmod - 4.61)) * src["ML_R"].data
        mass_err = np.abs(mass) * np.log(10.) * (.4 * mag_err)
        wcs = WCS(src["BINID"].header).celestial
        scales = (proj_plane_pixel_scales(wcs) * u.deg).to(u.arcsec)
        lengths = scales.to(u.rad).value * 16.5 * u.Mpc
        area = (lengths[0] * lengths[1]).to(u.kpc**2)
        factor = np.sqrt((1 - .2**2) * np.cos(np.deg2rad(inclination_deg))**2 + .2**2)
        density = (mass / area * factor).value
        density_err = (mass_err / area * factor).value
        maps = {"FLUX_R_corr": flux,
                "FLUX_R_corr_ERR": np.abs(flux) * (np.log(10.) / 2.5) * mag_err,
                "LOGMSTAR": np.log10(mass),
                "LOGMASS_SURFACE_DENSITY": np.log10(density),
                "LOGMASS_SURFACE_DENSITY_ERR": density_err / (density * np.log(10.))}
        return {name: dict(archive=differences(src[name].data, array),
                           fresh=differences(result[name].data, array))
                for name, array in maps.items()}


def write_replay(root, graph, out, runs):
    """Check the original file digests before replaying stored output pairs."""
    table = (SOURCE / "MAUVE_Inclination.dat").read_text().splitlines()
    inclination, = [float(line.split()[1]) for line in table if line.startswith("IC3392 ")]
    replay = {}
    for pair in graph["pairs"]:
        if pair["stage"] != "mass":
            continue
        label = pair["id"].split(".")[0]
        archived = root / graph["files"][pair["target"]]["path"]
        fresh, = (out / f"{label}-1/IC3392").glob("IC3392*_further.fits")
        if (digest(archived) != runs[label]["archived_sha256"]
                or digest(fresh) != runs[label]["rerun_sha256"][0]):
            raise ValueError("The mass comparison inputs have changed")
        replay[label] = replay_final(archived, fresh, inclination)
    with (out / "mass-replay.json").open("x") as stream:
        json.dump(dict(inclination_deg=inclination, runs=replay), stream, indent=2, allow_nan=False)
        stream.write("\n")


def stage_trial(root, files, pair, trial):
    """Copy only original fit inputs. Emulate Mass.sh's SFH16 alias without links."""
    trial.mkdir()
    folder = trial / "IC3392"
    folder.mkdir()
    refit = pair["variant"] == "SFH16"
    for role in ("spatial_binning", "sfh_maps", "sfh_weights", "config"):
        item = files[pair["inputs"][role]]
        source = root / item["path"]
        data = source.read_bytes()
        if hashlib.sha256(data).hexdigest() != item["sha256"]:
            raise ValueError(f"Input SHA-256 mismatch for {source.name}")
        name = source.name
        if role == "spatial_binning":
            if refit:
                name = "IC3392_SFH16_" + name.removeprefix("IC3392_")
            output = folder / (name.removesuffix(".gz").removesuffix(".fits") + "_further.fits")
        with (folder / name).open("xb") as stream:
            stream.write(data)
    return output


def prepare_output(root, destination):
    out = destination.resolve()
    if out.is_relative_to(root) or out.is_relative_to(SOURCE):
        raise ValueError("Choose new scratch outside both the reference and source trees")
    out.mkdir(parents=True, exist_ok=False)
    return out


def verified_cube(root, item, copy):
    """An optional byte-for-byte local copy can avoid repeated external reads."""
    source = root / item["path"]
    chosen = source if copy is None else copy.resolve(strict=True)
    if chosen.name != source.name or digest(chosen) != item["sha256"]:
        raise ValueError("Unexpected cube name or SHA-256")
    alternate = chosen.with_suffix("") if chosen.suffix == ".gz" else Path(str(chosen) + ".gz")
    if alternate.exists():
        raise ValueError("Found a competing observed cube")
    return chosen


def check_resources(snapshot):
    """Require the checkout's executable and read-only resources to match P0.1."""
    checksum = {name: sha for sha, name in
                (s.split("  ", 1) for s in (snapshot / "SHA256SUMS").read_text().splitlines())}
    if checksum["source/Mass.py"] != DRIVER_HASH or digest(SOURCE / "Mass.py") != DRIVER_HASH:
        raise ValueError("Expected the frozen Mass.py")
    templates = sorted((SOURCE / "EMILES_baseFe_safe").glob("*.fits"))
    if len(templates) != 477:
        raise ValueError("Expected the frozen E-MILES library")
    paths = [SOURCE / name for name in ("lsf_MILES", "lsf_MUSE-WFM-MILES",
                                        "BaSTI+Chabrier.dat", "MAUVE_Inclination.dat")]
    for path in paths + templates:
        key = "resources/" + str(path.relative_to(SOURCE))
        if path.resolve() != path or digest(path) != checksum[key]:
            raise ValueError(f"Unverified resource {key}")


def run_trial(root, files, pair, trial, cube):
    output = stage_trial(root, files, pair, trial)
    config = output.parent / "CONFIG"
    cmd = [sys.executable, "-I", "-B", "-u", str(SOURCE / "Mass.py"), "-g", "IC3392",
           "--root", str(trial), "--product-subdir", ".", "--fallback-root", str(trial),
           "--cube-root", str(cube.parent), "--ngist-config", str(config),
           "--template-library-dir", str(SOURCE / "EMILES_baseFe_safe"), "--lsf-dir", str(SOURCE),
           "--ncpus", "1", "--row-block-size", "16", "--sfh-weight-interpretation", "light_norm_to_r"]
    env = dict(os.environ, TMPDIR=str(trial), MPLBACKEND="Agg", MPLCONFIGDIR=str(trial / "matplotlib"))
    with (trial / "mass.log").open("xb") as log:
        subprocess.run(cmd, cwd=trial, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    with fits.open(output, mode="readonly") as hdus:
        hdr = hdus["ML_R"].header
        _, provenance = header_parts(hdus["ML_R"])
        if (len(hdus) != 18 or hdr["MLMODE"] != "light_norm_to_r" or hdr["MLNORM"] != "NGIST_PREPARED"
                or config_digest(hdr) != files[pair["inputs"]["config"]]["sha256"]
                or provenance["mass_script_sha256"] != DRIVER_HASH):
            raise ValueError(f"Incorrect mass output identity for {pair['id']}")
    return output


def main():
    import ppxf
    import scipy

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--inventory", required=True)
    parser.add_argument("--snapshot", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cube-copy", type=Path, help="Optional private copy with the original name and digest")
    args = parser.parse_args()
    if not all(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", x) for x in (args.inventory, args.snapshot)):
        parser.error("Invalid inventory or snapshot ID")
    root = args.workspace.resolve(strict=True)
    graph, _ = load_selection(root, args.inventory, args.snapshot)
    saved = yaml.safe_load(verified_file(root / "references/pairings" / args.inventory, "pairings.yaml").read_text())
    expected = [{k: v for k, v in p.items() if k != "evidence"} for p in saved["pairs"]]
    if (graph["cube"] != "IC3392" or saved["files"] != graph["files"] or expected != graph["pairs"]
            or saved["records"] != graph["records"]):
        raise ValueError("Unexpected IC3392 pairing record")
    snapshot = root / "references/legacy-pipeline" / args.snapshot
    check_resources(snapshot)
    files = graph["files"]
    cube = verified_cube(root, files["shared.observed_cube"], args.cube_copy)
    out = prepare_output(root, args.output)
    results = {}
    report = dict(cube="IC3392", inventory=args.inventory, snapshot=args.snapshot, records=graph["records"],
                  script_sha256=DRIVER_HASH, cube_sha256=files["shared.observed_cube"]["sha256"],
                  python=sys.version, astropy=astropy.__version__, numpy=np.__version__,
                  scipy=scipy.__version__, ppxf=ppxf.__version__, ncpus=1, row_block_size=16,
                  criterion="exact, including coverage and signed zero", runs=results)
    for pair in graph["pairs"]:
        if pair["stage"] != "mass":
            continue
        label = pair["id"].split(".")[0]
        item = files[pair["target"]]
        archive = root / item["path"]
        if digest(archive) != item["sha256"]:
            raise ValueError(f"Changed archive {label}")
        outputs = []
        for n in (1, 2):
            print(f"{label} trial {n}", flush=True)
            outputs.append(run_trial(root, files, pair, out / f"{label}-{n}", cube))
        original = compare_mass(archive, outputs[0])
        repeat = compare_mass(*outputs)
        results[label] = dict(archived_sha256=item["sha256"], rerun_sha256=[digest(p) for p in outputs],
                              inputs={k: files[v]["sha256"] for k, v in pair["inputs"].items()},
                              archive_vs_fresh=original, fresh_vs_repeat=repeat)
        print(f"{label} exact archive {original['exact_arrays']} repeat {repeat['exact_arrays']}", flush=True)
        (out / f"{label}.json").write_text(json.dumps(results[label], indent=2, allow_nan=False) + "\n")
    check_resources(snapshot)
    write_replay(root, graph, out, results)
    (out / "mass-reference.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return int(any(not result["fresh_vs_repeat"]["exact_arrays"]
                   or not result["fresh_vs_repeat"]["matching_headers"]
                   or set(result["fresh_vs_repeat"]["provenance_changes"]) - {"config_path"}
                   for result in results.values()))


if __name__ == "__main__":
    raise SystemExit(main())
