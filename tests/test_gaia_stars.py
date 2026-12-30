import numpy as np
from astropy.table import Table

from hapy.masktools import gaia


def make_table(rows):
    names = ["phot_g_mean_mag", "pmra", "pmdec", "pmra_error", "pmdec_error",
             "parallax", "parallax_error", "ruwe"]
    return Table(rows=rows, names=names)


def test_foreground_filter():
    # values for the first six are from Gaia DR3 or modeled on it
    tab = make_table([
        (15.12, 2.34, -9.56, 0.025, 0.025, 0.487, 0.027, 1.00),   # star at NGC 4138: keep
        (18.24, -1.96, -10.1, 0.14, 0.14, 0.870, 0.143, 0.96),    # star at UGC 4659: keep
        (17.43, 0.50, 0.00, 0.10, 0.10, 0.481, 0.100, 3.78),      # nucleus, parallax only: drop
        (18.00, 0.61, 0.00, 0.10, 0.10, 0.038, 0.100, 2.47),      # nucleus, proper motion: drop
        (18.69, 0.30, 0.00, 0.10, 0.10, -0.434, 0.100, 1.10),     # negative parallax: drop
        (12.00, 5.00, 0.00, 0.10, 0.10, 2.000, 0.100, 3.00),      # binary, large motion: keep
        (20.50, 9.00, 0.00, 0.10, 0.10, 0.100, 0.500, 1.00),      # fainter than the limit: drop
        (18.00, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan),  # no astrometry: drop
    ])
    keep = gaia.gaia_foreground_filter(tab)
    assert keep.tolist() == [True, True, False, False, False, True, False, False]


def test_filter_without_parallax_or_ruwe():
    tab = make_table([(15.0, 5.0, 0.0, 0.1, 0.1, 1.0, 0.1, 1.0)])
    tab.remove_columns(["parallax", "parallax_error", "ruwe"])
    assert gaia.gaia_foreground_filter(tab).tolist() == [True]


def test_masked_values_do_not_pass():
    tab = Table(make_table([(15.0, 5.0, 0.0, 0.1, 0.1, 1.0, 0.1, 1.0)]), masked=True)
    for name in ("pmra", "parallax"):
        tab[name].mask = True
    assert gaia.gaia_foreground_filter(tab).tolist() == [False]


def test_query_is_not_limited_to_2000_rows(monkeypatch):
    # astroquery's launch_job returns at most 2000 rows; launch_job_async does not
    n = 2500
    full = make_table([(15.0, 5.0, 0.0, 0.1, 0.1, 1.0, 0.1, 1.0)] * n)

    class Job:
        def __init__(self, tab):
            self.tab = tab

        def get_results(self):
            return self.tab

    class FakeGaia:
        @staticmethod
        def launch_job(query):
            return Job(full[:2000])

        @staticmethod
        def launch_job_async(query):
            return Job(full)

    monkeypatch.setattr(gaia, "Gaia", FakeGaia)
    assert len(gaia.gaia_stars_in_rectangle(186.9, 31.6, 1.2, 1.4)) == n
