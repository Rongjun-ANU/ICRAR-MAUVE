"""Portable build and FITS metadata for the restricted Hα trial."""

from hashlib import sha256
import json
from pathlib import Path

from astropy.io import fits

from .legacy import PROFILE
from .schema import validate_provenance


def digest(path):
    with Path(path).open("rb") as stream:
        result = sha256()
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            result.update(block)
        return result.hexdigest()


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def fingerprint(value):
    return sha256(canonical(value).encode("ascii")).hexdigest()


def primary_header(record):
    header = fits.Header()
    header["ORIGIN"] = "SIGMAnGO"
    header["PROFILE"] = (PROFILE, "Private H-alpha storage trial")
    for key, name in (("CUBEID", "cube"), ("RUN", "run"), ("SCHEMAV", "schema_version"),
                      ("BUILD", "build"), ("DATE", "created_utc"), ("SFRIMF", "imf"),
                      ("DUSTLAW", "dust_law"), ("FLAGVER", "flags_version")):
        header[key] = record[name]
    header["DIST_MPC"] = record["geometry"]["distance_mpc"]
    header["AREAKPC2"] = record["geometry"]["area_kpc2"]
    header["INCLFACT"] = record["geometry"]["inclination_factor"]
    header["PROVSHA"] = fingerprint(record)
    header["PROVJSON"] = canonical(record)
    return header


def parse_header(header, schema):
    try:
        record = json.loads(header["PROVJSON"])
        validate_provenance(record, schema)
        expected = primary_header(record)
        # Round-trip through FITS formatting for the floating-point summary cards.
        expected = fits.Header.fromstring(expected.tostring())
        for key, value in expected.items():
            if header.count(key) != 1 or header[key] != value:
                raise ValueError(f"Inconsistent provenance keyword {key}")
        return record
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Invalid trial provenance: {exc}") from exc
