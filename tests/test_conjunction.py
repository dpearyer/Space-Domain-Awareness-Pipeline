import numpy as np
from sgp4.api import WGS72, Satrec

from sda import conjunction


def make(satnum, m_deg, inc=51.6, raan=120.0):
    s = Satrec()
    a = 6378.135 + 420.0
    n = np.sqrt(398600.8 / a**3) * 60.0          # rad/min
    s.sgp4init(WGS72, "i", satnum, 27000.0, 0.0, 0.0, 0.0, 0.0001,
               0.0, np.radians(inc), np.radians(m_deg), n, np.radians(raan))
    return s


def test_crossing_orbits_meet_at_the_node():
    a = make(1, 0.0, inc=51.6)
    b = make(2, 0.0, inc=52.6)
    t_s = np.arange(0.0, 3601.0, 60.0)               # grid starts 10 min before epoch
    jd = np.full_like(t_s, a.jdsatepoch)
    fr = a.jdsatepochF - 600 / 86400 + t_s / 86400
    hits = conjunction.screen("A", a, [("B", b)], jd, fr, t_s)
    assert hits[0]["miss_km"] < 1.0
    assert abs(hits[0]["tca_s"] - 600) < 5