"""
Best distance for each Virgo filament galaxy.

Vbest is one velocity per galaxy that gives its distance with H0 = 74 km/s/Mpc:

- Virgo cluster members (cluster_member) get the velocity for 16.5 Mpc, because
  their own velocities do not give a distance.
- All other galaxies get Vcosmic, which is their distance * 74.

make_vbest_table.py adds Vbest and Vbest_source to a copy of
vf_v2_environment.fits. Code that needs a distance should read it from here, so
that H0 always matches.
"""

from pathlib import Path

import numpy as np
from astropy.table import Table

VIRGO_TABLE_DIR = Path("~/research/Virgo/tables-north/v2")
VBEST_FILENAME = "vf_v2_environment_vbest.fits"
VBEST_FILE = VIRGO_TABLE_DIR / VBEST_FILENAME

# distance of the Virgo cluster (Mei et al. 2007, ApJ, 655, 144)
VIRGO_CLUSTER_DISTANCE_MPC = 16.5

# H0 behind Vcosmic in vf_v2_environment.fits, so Vbest uses it too
VBEST_H0 = 74.0


def vbest_to_distance(vbest):
    """Distance in Mpc. Do not use a cosmology with another H0."""
    return np.asarray(vbest, dtype=float) / VBEST_H0


def add_vbest(env):
    """
    Add Vbest and Vbest_source to the environment table.

    Vbest_source is virgo_cluster, measured (Vcosmic from a redshift-independent
    distance, where Vmedian > 0), or flow_model (Vcosmic from the Virgo infall
    model, which is unreliable near the cluster).
    """
    member = np.array(env["cluster_member"], dtype=bool)
    measured = np.array(env["Vmedian"], dtype=float) > 0
    vcosmic = np.array(env["Vcosmic"], dtype=float)

    bad = ~member & ~(vcosmic > 0)
    if bad.any():
        raise ValueError(f"{bad.sum()} galaxies outside Virgo have no positive Vcosmic")

    env["Vbest"] = np.where(member, VIRGO_CLUSTER_DISTANCE_MPC * VBEST_H0, vcosmic)
    env["Vbest"].unit = "km/s"
    env["Vbest_source"] = np.select(
        [member, measured], ["virgo_cluster", "measured"], "flow_model"
    )
    env.meta["VBEST_H0"] = VBEST_H0
    return env


def read_vbest(filename=VBEST_FILE):
    """Return {VFID: (distance in Mpc, source)}."""
    filename = Path(filename).expanduser()
    if not filename.exists():
        raise FileNotFoundError(f"{filename} not found. Run make_vbest_table.py to make it.")

    env = Table.read(filename)
    if "Vbest" not in env.colnames:
        raise KeyError(f"No Vbest column in {filename}. Run make_vbest_table.py to add it.")

    text = lambda x: (x.decode() if isinstance(x, bytes) else str(x)).strip()
    return {
        text(vfid): (float(distance), text(source))
        for vfid, distance, source in zip(
            env["VFID"], vbest_to_distance(env["Vbest"]), env["Vbest_source"]
        )
    }


def get_scheme_distance(cutout_dir, scheme="generic", tabledir=None):
    """
    Distance in Mpc for a cutout directory named VFIDxxxx-...

    Returns None unless scheme is "virgo".
    """
    if scheme != "virgo":
        return None
    vfid = Path(cutout_dir).name.split("-")[0]
    filename = Path(tabledir or VIRGO_TABLE_DIR) / VBEST_FILENAME
    distances = read_vbest(filename)
    if vfid not in distances:
        raise ValueError(f"Could not find {vfid} in {filename}")
    return distances[vfid][0]
