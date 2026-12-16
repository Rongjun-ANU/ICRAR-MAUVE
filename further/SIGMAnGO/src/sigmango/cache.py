"""Experimental P8 prefix receipts. No production reader uses this module."""
from hashlib import sha256
import json

import numpy as np


def numerical_key(arrays, recipe):
    """Hash named arrays in their actual iteration order, including dtype and shape."""
    h = sha256(json.dumps(recipe, sort_keys=True, allow_nan=False).encode())
    for name, a in sorted(arrays.items()):
        if a.dtype.hasobject:
            raise ValueError("No object arrays")
        h.update(json.dumps([name, a.dtype.str, a.shape]).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def save(folder, key, data):
    """Single writer per new directory. Only a complete receipt permits a read."""
    path = folder / "prefix.npz"
    with path.open("xb") as stream:
        np.savez(stream, **data)
    with (folder / "receipt").open("x") as stream:
        stream.write(key + " " + sha256(path.read_bytes()).hexdigest())


def load(folder, key):
    path = folder / "prefix.npz"
    receipt = (folder / "receipt").read_text()
    if receipt != key + " " + sha256(path.read_bytes()).hexdigest():
        raise ValueError("Invalid checkpoint")
    with np.load(path, allow_pickle=False) as data:
        return dict(data)
