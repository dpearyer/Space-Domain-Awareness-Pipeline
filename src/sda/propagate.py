"""Step 2: propagate with SGP4 and convert TEME to standard frames."""
import numpy as np
from sgp4.api import SatrecArray, jday
from skyfield.api import EarthSatellite, load
from skyfield.framelib import itrs


def time_grid(start: tuple, hours: float = 24.0, step_s: float = 60.0):
    """Julian date arrays (whole + fraction) from a UTC start tuple (Y, M, D, h, m, s)."""
    jd0, fr0 = jday(*start)
    offsets_days = np.arange(0.0, hours * 3600.0 + step_s, step_s) / 86400.0
    jd = np.full_like(offsets_days, jd0)
    fr = fr0 + offsets_days
    return jd, fr, offsets_days * 86400.0   # last item: seconds since start


def propagate_teme(sats, jd, fr):
    """Propagate many satellites at once (vectorized C code).

    Returns r, v in TEME with shape (n_sats, n_times, 3) in km and km/s,
    plus an error-code array (0 = OK; non-zero = SGP4 failed, e.g. decayed).
    """
    arr = SatrecArray([s for _, s in sats])
    err, r, v = arr.sgp4(jd, fr)
    return r, v, err


def to_gcrs_and_itrs(satrec, utc_start: tuple, seconds):
    """GCRS (inertial) and ITRS (Earth-fixed) positions in km, plus lat/lon.

    Skyfield runs SGP4 itself and handles TEME -> GCRS (precession, nutation)
    and GCRS -> ITRS (Earth rotation, polar motion).
    """
    ts = load.timescale()
    sat = EarthSatellite.from_satrec(satrec, ts)
    y, mo, d, h, mi, s = utc_start
    t = ts.utc(y, mo, d, h, mi, s + np.asarray(seconds))
    geo = sat.at(t)
    r_gcrs = geo.position.km.T
    r_itrs = geo.frame_xyz(itrs).km.T
    sub = geo.subpoint()
    return r_gcrs, r_itrs, sub.latitude.degrees, sub.longitude.degrees