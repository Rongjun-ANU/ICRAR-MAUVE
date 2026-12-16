import numpy as np
import pytest
from astropy.io import fits

from scripts.storage_trial import encode, decode, same, FIELDS


def test_independent_support():
    bins = np.array([[3., 3., 8., np.nan]])
    ids = np.array([3, 8])
    fields = [np.array([[-0.,np.nan,np.inf,np.nan]]),
              np.array([[np.nan,1.,-np.inf,np.nan]])]
    columns = [fits.Column(name="BINID", format="K", array=ids)]
    masks = []
    for key, a in zip(FIELDS[:2], fields):
        values, mask = encode(a,bins,ids)
        columns.append(fits.Column(name=key, format="D", array=values))
        masks.append(mask)
    f = fits.HDUList([fits.PrimaryHDU(),fits.ImageHDU(bins,name="BINID"),
                      fits.ImageHDU(np.stack(masks),name="SUPPORT"),
                      fits.BinTableHDU.from_columns(columns,name="MODEL_RESULTS")])
    for name,a in zip(FIELDS[:2],fields):
        same(a,decode(f,name))


@pytest.mark.parametrize("x,y", [(1.,2.), (0.,-0.), (np.inf,-np.inf)])
def test_conflicting_bin(x,y):
    with pytest.raises(ValueError):
        encode(np.array([[x,y]]),np.array([[4,4]]),np.array([4]))
