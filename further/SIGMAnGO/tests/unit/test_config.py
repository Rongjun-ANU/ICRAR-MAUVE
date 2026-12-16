import pytest

from sigmango.config import GasSettings, read_inclination
from sigmango import Layout, Run, build_run


def test_wrong_variant_or_band_cannot_become_a_gas_run(tmp_path):
    with pytest.raises(ValueError):
        Run("IC3392", "8900", "SFH16")
    with pytest.raises(ValueError):
        Run("IC3392", "7000", keyword="SFH16")
    layout = Layout.from_workspace(Run("IC3392", "7000", "SFH16"), tmp_path, tmp_path / "res")
    with pytest.raises(ValueError, match="SFH16"):
        build_run(layout, "ambiguous", ["gas"])
    assert not layout.work.exists()


def test_limits_defaults_and_inclination(tmp_path):
    default = GasSettings()
    assert (default.law, default.distance_mpc, default.cut, default.noise) == ("Calzetti", 16.5, 3., 20.)
    for settings in (dict(distance_mpc=0), dict(cut=-1), dict(noise=float("nan")),
                     dict(inclination_deg=91), dict(distance_mpc=True), dict(law="unknown")):
        with pytest.raises(ValueError):
            GasSettings(**settings)
    table = tmp_path / "inc"
    with pytest.raises(FileNotFoundError):
        read_inclination(table, "IC3392")
    table.write_text("NGC4567 49\nNGC4568 70\nIC3392 68\n")
    assert read_inclination(table, "IC3392") == 68
    assert read_inclination(table, "NGC4567_8") is None
    for rows in ("IC3392 0\nIC3392 68\n", "IC3392 nan", "IC3392 -1", "IC3392 3 4"):
        table.write_text(rows)
        with pytest.raises(ValueError):
            read_inclination(table, "IC3392")
