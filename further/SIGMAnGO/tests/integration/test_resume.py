import json

import numpy as np
import pytest

from scripts.resume_trial import snapshot
from sigmango import cache
from sigmango.models import pyqz


def test_input_invalidation():
    arrays = {k:np.arange(3) for k in ("fluxes","errors","support","sorted_ids","order","initial_keys")}
    recipe = dict(grid="a", method="pyqz", seed=42, software="a", code="a", draws=800)
    key = cache.numerical_key(arrays,recipe)
    for k in arrays:
        assert cache.numerical_key(dict(arrays,**{k:arrays[k]+1}),recipe) != key
    for k in recipe:
        assert cache.numerical_key(arrays,dict(recipe,**{k:"changed"})) != key
    assert cache.numerical_key(dict(reversed(list(arrays.items()))),recipe) == key


def test_failed_prefix_and_corruption(tmp_path):
    row = dict.fromkeys(pyqz.IMAGES,np.nan)
    row.update(flag=-99,valid=0)
    data = snapshot([row],[[7,"solver failure"]],np.array([7,9]))
    with pytest.raises(FileNotFoundError):
        cache.load(tmp_path,"key")
    cache.save(tmp_path,"key",data)
    saved = cache.load(tmp_path,"key")
    assert json.loads(str(saved["failures"])) == [[7,"solver failure"]]
    assert saved["ids"].tolist() == [7] and saved["flag"].tolist() == [-99]
    assert np.isnan(saved["o_h"][0]) and saved["valid"].tolist() == [0]
    with pytest.raises(ValueError):
        cache.load(tmp_path,"other")
    with (tmp_path/"prefix.npz").open("ab") as stream:
        stream.write(b"broken")
    with pytest.raises(ValueError):
        cache.load(tmp_path,"key")
