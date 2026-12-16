"""Check the P4 notebook comparison itself, including negative cases."""
import numpy as np
import pytest


def test_comparison_keeps_individual_ids_weights_and_errors(tmp_path):
    from scripts.check_notebooks import compare

    arrays = dict(ids=np.array([7, 2, 0]), selected=np.array([False, True, True]),
                  errors=np.array([np.nan, -0., 3.]), weights=np.array([2., 2., 1.]))
    result = compare(tmp_path, "matching", arrays, arrays)
    assert result["selected"]["true"] == 2
    with np.load(tmp_path / "matching.npz", allow_pickle=False) as saved:
        assert set(saved) == set(arrays)
        assert np.signbit(saved["errors"][1])
        np.testing.assert_equal(saved["ids"], arrays["ids"])
    for key, data in (("ids", [7, 0, 2]), ("selected", [True, False, True]),
                      ("errors", [np.nan, 0., 3.]), ("weights", [2., 1., 2.])):
        with pytest.raises(ValueError, match=key):
            compare(tmp_path, "changed", arrays, dict(arrays, **{key: np.array(data)}))
        assert not (tmp_path / "changed.npz").exists()
    with pytest.raises(ValueError):
        compare(tmp_path, "changed", arrays, {})


def test_paper_profile_and_ordered_categories(tmp_path):
    from scripts.check_notebooks import run_paper

    fake = {2: "", 3: "count_rows = []", 4: ""}
    with pytest.raises(ValueError, match="loader"):
        run_paper(fake, tmp_path, tmp_path)


def test_reject_unexpected_alias_or_mass_route(tmp_path):
    from scripts.check_notebooks import paths_for

    paths = paths_for(tmp_path, "IC3392", "7000_SFH16")
    assert paths["mass"].parent.name == paths["sfh"].parent.name == "IC3392_SFH16"
    assert paths["gas"].parent.name == paths["ew"].parent.name == "IC3392"
    with pytest.raises(ValueError):
        paths_for(tmp_path, "IC3392", "8900_SFH16")
    with pytest.raises(ValueError):
        paths_for(tmp_path, "../NGC4567_8", "7000")
