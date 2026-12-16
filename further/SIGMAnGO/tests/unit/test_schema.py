"""The legacy FITS contract is executable without any MAUVE data files."""

from dataclasses import replace

import numpy as np
import pytest

from sigmango.io.schema import load_schema, validate_fields, validate_provenance


@pytest.fixture(scope="module")
def schema():
    return load_schema()


def test_seven_layouts_and_extra_oxygen_lines(schema):
    assert {key: len(fields) for key, fields in schema.layouts.items()} == {
        ("7000", "gas"): 371, ("8900", "gas"): 423,
        ("7000", "stellar"): 18, ("7000_SFH16", "stellar"): 18, ("8900", "stellar"): 18,
        ("7000", "ewha"): 7, ("8900", "ewha"): 7,
    }
    gas = schema.layouts["7000", "gas"]
    extra = schema.layouts["8900", "gas"].keys() - gas.keys()
    assert len(extra) == 52
    for line in ("OII7318", "OII7319", "OII7329", "OII7330"):
        assert sum(name.startswith(line + "_") for name in extra) == 13
    assert sum(f.action == "Reference" for f in gas.values()) == 90
    assert sum(f.action == "View" for f in gas.values()) == 48 + 13
    assert all(f.action != "Retire" for fields in schema.layouts.values() for f in fields.values())


def test_units_and_selections_are_independent(schema):
    gas = schema.layouts["7000", "gas"]
    assert gas["HALPHA_SFR_CORR"].target == "SFR_HA"
    sfr = gas["HALPHA_SFR_CORR_HII"]
    assert (sfr.target, sfr.selection, sfr.unit) == ("SIGMA_SFR", "HII", "M_sun/yr/kpc2")
    assert gas["LOGSFR_SURFACE_DENSITY_UPPER"].target == "LOG_SIGMA_SFR"
    assert gas["LOGSFR_SURFACE_DENSITY_UPPER"].physical_unit == "M_sun/yr/kpc2"
    assert gas["HALPHA_LUMINOSITY_CORR"].target == "L_HA"
    assert "SUBSTITUTED" in schema.masks
    assert "UPPER" in schema.masks
    assert gas["HA6562_FLUX_ERR_CORR_SF"].target == "HA6562_FLUX_ERR_CORR"
    assert gas["HA6562_FLUX_CORR_HII"].target == "HA6562_FLUX_CORR"
    with pytest.raises(ValueError, match="unit|dimension"):
        validate_fields([replace(sfr, target="SFR_HA"), gas["HALPHA_SFR_CORR"]], schema)


@pytest.mark.parametrize("name,region", [
    ("O_H_COMBINED_C20_HII_ERR", "HII"), ("O_H_JY22_SF_16", "SF"),
    ("O_H_JY22_PREDEP_HII_84", "HII"), ("LOG_U_NEBULABAYES_SF_CI68_HIGH", "SF"),
    ("LOG_PK_NEBULABAYES_HII_CI68_LOW", "HII"), ("O_H_NEBULABAYES_SF_MODE", "SF"),
    ("O_DPLUS_NII_OII7325_HII_ERR", "HII"), ("PYQZ_FLAG_HII", "HII"),
])
def test_embedded_region_and_method_domains_are_preserved(schema, name, region):
    f = schema.resolve("8900", "gas", name.lower())
    assert f.selection == region and f.action == "Keep" and f.target == name
    assert f.validity and f.definition


def test_sentinels_primary_and_bin_ownership(schema):
    flag = schema.resolve("7000", "gas", "PYQZ_FLAG_SF")
    assert flag.dtype == "int32" and flag.fill == "-99"
    assert schema.resolve("7000", "gas", "NII_BPT").fill == "-1"
    assert schema.resolve("7000", "ewha", "OBS_HA6562_FLUX").kind == "PRIMARY"
    assert schema.resolve("7000", "ewha", "CONT_HA_NPIX").dtype == "int16"
    assert schema.resolve("7000", "stellar", "FLUX_R_corr").target == "FLUX_R_CORR"
    assert schema.resolve("7000_SFH16", "stellar", "BINID").requires == "7000.spatial_binning"
    assert schema.resolve("7000", "gas", "BIN_ID").requires == "7000.gas_bin"
    assert schema.resolve("8900", "gas", "").kind == "PRIMARY"
    with pytest.raises(KeyError):
        schema.resolve("7000", "gas", "BINID")
    with pytest.raises(KeyError):
        schema.resolve("7000", "gas", "NII_BPT", extver=2)
    with pytest.raises(KeyError):
        schema.resolve("7000_SFH16", "gas", "NII_BPT")
    with pytest.raises(KeyError):
        schema.resolve("7000", "gas", "OII7318_FLUX")


def test_reject_duplicate_and_invalid_mappings(schema):
    gas = schema.layouts["7000", "gas"]
    f = gas["HA6562_FLUX_CORR"]
    scoped = gas["HA6562_FLUX_CORR_HII"]
    with pytest.raises(ValueError, match="duplicate"):
        validate_fields([f, replace(f, name=f.name.lower())], schema)
    with pytest.raises(ValueError, match="target"):
        validate_fields([f, replace(f, name="OTHER")], schema)
    with pytest.raises(ValueError, match="selection"):
        validate_fields([f, replace(scoped, selection="TYPO")], schema)
    with pytest.raises(ValueError, match="target"):
        validate_fields([replace(scoped, target="NONEXISTENT")], schema)
    with pytest.raises(ValueError, match="selection"):
        validate_fields([f, replace(scoped, selection="SF")], schema)
    other = gas["HA6562_FLUX_ERR_CORR"]
    with pytest.raises(ValueError, match="target"):
        validate_fields([other, replace(scoped, target=other.target)], schema)
    with pytest.raises(ValueError, match="target"):
        validate_fields([replace(gas["NII_BPT"], target="HA_SFR_INPUT")], schema)


def test_region_view_preserves_each_inputs_own_missing_values(schema):
    field = schema.resolve("7000", "gas", "HA6562_FLUX_ERR_CORR_SF")
    error = np.array([[np.nan, 1., 2.]])
    sf = np.array([[True, True, False]])
    view = field.view({"HA6562_FLUX_ERR_CORR": error}, {"SF": sf})
    np.testing.assert_equal(view, [[np.nan, 1., np.nan]])
    assert error[0, 2] == 2
    with pytest.raises(ValueError):
        field.view({field.target: error}, {"SF": sf[0]})
    with pytest.raises(ValueError):
        field.view({field.target: error}, {"SF": sf.astype(int)})
    with pytest.raises(ValueError):
        field.view({field.target: error.astype("f4")}, {"SF": sf})
    with pytest.raises(KeyError):
        field.view({field.target: error}, {"HII": sf})


def test_provenance_contract(schema):
    fields = dict(schema_version=schema.version, software_version="0.1.dev", source_sha256="a"*64,
                  recipe_sha256="b"*64, input_sha256={"gas_bin": "c"*64, "config": "e"*64},
                  resource_sha256={"inclination": "d"*64}, resource_versions={"inclination": "1"},
                  cube="IC3392", run="7000", product="gas",
                  build="trial-01", created_utc="2026-12-14T00:00:00Z", seed=0,
                  geometry={"area_kpc2": 0.01, "inclination_factor": 0.8, "distance_mpc": 16.5},
                  dust_law="calzetti", imf="Chabrier", calibrations=["D16"], flags_version="1")
    validate_provenance(fields, schema)
    validate_provenance(fields | dict(product="stellar", run="7000_SFH16"), schema)
    for changes in [dict(seed=None), dict(source_sha256="invalid"), dict(schema_version="other"),
                    dict(input_sha256={"/private/legacy.fits": "f"*64}), dict(geometry={}),
                    dict(build="../old"), dict(created_utc="yesterday"), dict(filename="/secret"),
                    dict(geometry={**fields["geometry"], "area_kpc2": -1}),
                    dict(input_sha256={"gas_bin": "c"*64}), dict(resource_versions={}),
                    dict(resource_versions={"inclination": "/private/versions"}),
                    dict(run="7000_SFH16"), dict(created_utc=None), dict(source_sha256=None),
                    dict(geometry={**fields["geometry"], "area_kpc2": True})]:
        with pytest.raises(ValueError):
            validate_provenance(fields | changes, schema)


def test_physical_legacy_conventions(schema):
    gas = schema.layouts["7000", "gas"]
    assert gas["O_PLUS_NII_OII7325_HII"].scale == "linear"
    assert gas["O_H_NII_OII7325_HII"].scale == "12+log10"
    assert gas["O_H_NII_OII7325_HII_ERR"].physical_unit == "dex"
    assert gas["HA6562_FLUX"].unit == ""
    assert "1e-20" in gas["HA6562_FLUX"].physical_unit
    assert gas["HA6562_FLUX"].action == "Reference"
    assert gas["LOGSFR_SURFACE_DENSITY"].action == "Keep"
    assert gas["NB_VALID_HII"].fill == "-99"
    assert gas["NII_OII7325_VALID_HII"].fill == "0"
