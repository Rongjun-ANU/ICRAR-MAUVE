"""Test the independent comparison and the small, name-keyed P5B summary."""

from astropy.table import Table
import numpy as np
import pytest

from scripts.check_stellar import compare_totals, wiki_rows, write_summary


def test_quick_table_joins_by_galaxy_and_rejects_ambiguity(tmp_path):
    rows = Table(dict(Galaxy=["NGC4568", "IC3392", "NGC4567"], logMstar=[11., 9., 10.],
                      logSFR=[1.,2.,3.], logMHI=[9.,8.,7.], logMH2=[8.,7.,6.],
                      DMS=[1.,2.,3.], vel=[500,1000,1200]))
    rows.write(tmp_path / "mauve_master_wiki.fits")
    extra = rows[::-1]
    extra["class"] = [3., 1., 2.]
    extra.write(tmp_path / "mauve_master_wiki_newclass.fits")
    z = tmp_path / "new_redshifts"
    z.write_text("IC3392 .004\nNGC4567 .007\nNGC4568 .008\n")
    galaxies = wiki_rows(tmp_path, z)
    assert set(galaxies) == {"IC3392", "NGC4567", "NGC4568"}
    assert galaxies["NGC4567"]["wiki_class"] == 3
    assert galaxies["NGC4568"]["z"] == .008
    record = dict(integrated=dict(log_mstar=9.671301348560466, log_l_r=9.53, ml_r=1.37,
                                  magnitude_r=11.86, magnitude_r_uncorrected=12., mass_bins=10, mass_spaxels=55))
    dest = tmp_path / "stellar.dat"
    write_summary(dest, "trial", galaxies["IC3392"], {"7000_SFH16": record})
    result = Table.read(dest, format="ascii.ecsv")
    assert result["wiki_logMstar"][0] == 9. and result["z"][0] == .004
    assert result["logMstar"][0] == record["integrated"]["log_mstar"]
    assert result["run"][0] == "7000_SFH16"
    z.write_text("IC3392 .003\nIC3392 .004\nNGC4567 .007\nNGC4568 .008\n")
    with pytest.raises(ValueError, match="Duplicate"):
        wiki_rows(tmp_path, z)
    z.write_text("IC3392 .004\nNGC4567 .007\nNGC4568 .008\n")
    extra["vel"][0] += 1
    extra.write(tmp_path / "mauve_master_wiki_newclass.fits", overwrite=True)
    with pytest.raises(ValueError, match="vel"):
        wiki_rows(tmp_path, z)


def test_displayed_mass_is_not_an_exact_numerical_reference():
    totals = dict(log_mstar=9.671301348560466, log_l_r=9.53, ml_r=1.37, magnitude_r=11.86)
    compare_totals(totals, totals)
    with pytest.raises(ValueError, match="log_mstar"):
        compare_totals(totals, {**totals, "log_mstar": np.nextafter(totals["log_mstar"], 10.)})
