"""
Continuum scales for CS-gr images that were over- or under-subtracted.

CS-gr images use a continuum scale of 1. The exceptions are listed in
csgr_continuum_scales.csv, by image tag. They come from a visual check of the
images where the parts of the galaxy with the least Halpha had an EW well
below the stellar absorption. Each scale puts the typical EW of those parts at
the absorption expected for the galaxy's g-r color.

IC 1131 is the one under-subtracted image. Its scale matches the Halpha EW of
the nucleus in SDSS.
"""

from pathlib import Path

from astropy.table import Table

CONTINUUM_SCALE_FILE = Path(__file__).with_name("csgr_continuum_scales.csv")


def get_continuum_scale(tag, filename=CONTINUUM_SCALE_FILE):
    """Return the CS-gr continuum scale for an image, or 1.0 if it isn't listed."""
    table = Table.read(filename, format="ascii.csv", comment="#")
    scales = {str(t).strip(): float(s) for t, s in zip(table["TAG"], table["SCALE"])}
    return scales.get(str(tag).strip(), 1.0)
