"""Check FITS type and flag distributions without recoding missing states."""

import numpy as np
import pytest

from scripts.quality_inventory import distribution, write_inventory


def test_flag_counts_preserve_sign_and_width():
    values = np.array([[-99, 0, 0, 1, 91234]], dtype=">i4")
    row = distribution("PYQZ_FLAG", values)
    assert row == {"dtype": "int32", "counts": {"-99": 1, "0": 2, "1": 1, "91234": 1}}
    mask = distribution("HII", np.array([[True, False, True]]))
    assert mask == {"dtype": "uint8", "counts": {"0": 1, "1": 2}}


def test_native_codes_and_ew_counts():
    values = np.array([[np.nan, -1., 0., 1.]])
    assert distribution("NII_HA_BPT", values)["counts"] == {"NaN": 1, "-1.0": 1, "0.0": 1, "1.0": 1}
    count = distribution("CONT_HA_NPIX", np.array([[0, 1, 41000]], np.int32))
    assert count == {"dtype": "int32", "zero": 1, "maximum": 41000}


def test_protect_prior_inventory(tmp_path):
    path = tmp_path / "existing"
    path.write_text("retained")
    with pytest.raises(FileExistsError):
        write_inventory(tmp_path, "one", "two", path)
    assert path.read_text() == "retained"
