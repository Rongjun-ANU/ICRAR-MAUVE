"""Spectral coverage is a property of a run, independent of detections."""

from astropy.io import fits
import numpy as np
import pytest

from sigmango.io.schema import load_schema
from sigmango.io.development import development_layout


BASE = "HB4861 OIII4958 OIII5006 NII5754 OI6300 SIII6312 OI6363 NII6548 HA6562 NII6583 SII6716 SII6730".split()
RED = "OII7318 OII7319 OII7329 OII7330".split()


def names(lines):
    return [line + suffix for line in lines for suffix in ("_FLUX", "_FLUX_ERR")]


def test_nominal_range_and_complete_input_pairs_are_both_required():
    from sigmango.coverage import LineCoverage

    all_names = names(BASE + RED + ["SIII9068"])
    short = LineCoverage.from_names(all_names, 4800, 7000)
    assert short.supports("NII_K25") and short.supports("TE_NII")
    assert not short.supports("NII_OII7325") and not short.supports("BR24_DIRECT")
    assert set(short.missing("NII_OII7325")) == set(RED)
    long = LineCoverage.from_names(all_names, 4800, 8900)
    assert long.supports("NII_OII7325") and not long.supports("BR24_DIRECT")
    assert long.missing("BR24_DIRECT") == ("SIII9068",)
    assert not long.supports("TE_SIII_BR24")
    assert LineCoverage.from_names(all_names, 4800, 9069).supports("BR24_DIRECT")
    alias = LineCoverage.from_names(names(BASE + RED + ["SIII9069"]), 4800, 9300)
    assert alias.supports("BR24_DIRECT")
    for key in ("OII7319_FLUX_ERR", "OII7329_FLUX", "OIII4958_FLUX"):
        partial = LineCoverage.from_names([k for k in all_names if k != key], 4800, 9300)
        assert not partial.supports("NII_OII7325")
        assert not partial.supports("BR24_DIRECT")
        assert partial.supports("TE_SIII_BR24") and partial.supports("NII_K25")
    with pytest.raises(ValueError):
        LineCoverage.from_names(all_names, 8900, 7000)
    with pytest.raises(ValueError):
        LineCoverage.from_names(all_names + ["SIII9068_FLUX"], 4800, 9500)


def test_header_scan_counts_weak_lines_and_rejects_orphan_errors(tmp_path):
    from sigmango.coverage import LineCoverage

    path = tmp_path / "bin.fits.gz"
    hdus = [fits.PrimaryHDU()]
    for key in names(BASE + RED) + ["SIII9068_FLUX_ERR"]:
        hdus.append(fits.ImageHDU(np.full((2, 3), np.nan), name=key.lower()))
    fits.HDUList(hdus).writeto(path)
    inventory = LineCoverage.from_fits(path, dict(GAS={"LMIN": 4800, "LMAX": 9300}))
    assert inventory.supports("NII_OII7325")
    assert not inventory.supports("BR24_DIRECT")
    assert inventory.reason("SIII9068") == "missing flux"


def test_unsupported_methods_are_not_called_and_do_not_allocate_outputs():
    from sigmango.coverage import LineCoverage

    calls = []
    def run(key):
        calls.append(key)
        return key

    methods = ("TE_NII", "NII_K25", "TE_SIII_BR24", "BR24_DIRECT", "NII_OII7325")
    operations = {k: lambda k=k: run(k) for k in methods}
    for band, expected in [(7000, ["TE_NII", "NII_K25"]),
                           (8900, ["TE_NII", "NII_K25", "NII_OII7325"]),
                           (9400, list(methods))]:
        calls.clear()
        coverage = LineCoverage.from_names(names(BASE + RED + ["SIII9068"]), 4800, band)
        assert list(coverage.evaluate(operations)) == expected
        assert calls == expected


@pytest.mark.parametrize("run", ["7000", "8900"])
def test_method_outputs_errors_flags_and_regional_aliases_follow_the_same_rule(run):
    layout = development_layout(load_schema(), run, "gas")
    assert not any("BR24" in key for key in layout.order)
    assert ("O_H_NII_OII7325" in layout.order) == (run == "8900")
    assert ("TE_OIII_NII_CHAIN_ERR" in layout.order) == (run == "8900")
    assert ("NII_OII7325_VALID" in layout.quality) == (run == "8900")
    assert {"TE_NII", "TE_NII_ERR", "O_H_NII_K25", "O_H_NII_K25_ERR", "NII_K25_VALID"} <= set(layout.order)
    assert not any("BR24" in key for key in layout.targets)
    assert not set(layout.skipped) & set(layout.order)
    assert "SIII9068" in layout.skipped["BR24_DIRECT_VALID"]
    assert "SIII9068" in layout.skipped["O_H_BR24_DIRECT_ERR"]
    assert "BR24_DIRECT_VALID_HII" in layout.legacy
    assert len(layout.order) == (186 if run == "7000" else 223)


def test_optional_lines_missing_in_an_individual_run():
    from sigmango.coverage import LineCoverage

    for missing in ("NII5754", "NII6548", "SIII6312", "OII7318"):
        coverage = LineCoverage.from_names(names([v for v in BASE + RED if v != missing]), 4800, 8900)
        layout = development_layout(load_schema(), "8900", "gas", coverage=coverage)
        assert missing + "_FLUX_CORR" not in layout.order
        assert missing + "_GOOD" not in layout.order
        assert ("O_H_NII_K25" in layout.order) == (missing not in ("NII5754", "NII6548"))
        assert ("O_H_NII_OII7325" in layout.order) == (missing == "SIII6312")
        assert "O_H_PG16_SCAL" in layout.order and "O_H_D16" in layout.order
        assert "O_H_PG16" not in layout.order
        assert "NE_SII" in layout.order


def test_low_cutoff_missing_core_and_isolated_optional_line():
    from sigmango.coverage import LineCoverage

    schema = load_schema()
    short = LineCoverage.from_names(names(BASE + RED), 4900, 8900)
    with pytest.raises(ValueError, match="HB4861"):
        development_layout(schema, "8900", "gas", coverage=short)
    names_in_band = names(BASE + RED)
    names_in_band.remove("OII7318_FLUX_ERR")
    partial = LineCoverage.from_names(names_in_band, 4800, 8900)
    layout = development_layout(schema, "8900", "gas", coverage=partial)
    assert partial.reason("OII7318") == "missing error"
    assert "OII7318_FLUX_ERR_CORR" not in layout.order
    assert "OII7319_FLUX_CORR" in layout.order
    assert "O_H_NII_OII7325_ERR" not in layout.order
    assert "O_H_NII_OII7325_SF_ERR" not in layout.targets
    assert "TE_NII" in layout.order and "SIII6312_FLUX_CORR" in layout.order
