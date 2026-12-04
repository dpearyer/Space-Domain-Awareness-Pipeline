import numpy as np
import pytest
from sgp4.api import Satrec

from sda import dynamics
from sda.data import parse_tle
from sda.dynamics import MU, R_E


def leo_state():
    r = R_E + 420.0
    vc = np.sqrt(MU / r)
    return np.array([r, 0.0, 0.0]), np.array([0.0, vc * np.cos(0.9), vc * np.sin(0.9)])


@pytest.mark.parametrize("use_j2", [False, True])
def test_energy_is_conserved(use_j2):
    r0, v0 = leo_state()
    t = np.linspace(0, 86400, 1441)
    st = dynamics.propagate(r0, v0, t, use_j2=use_j2)
    e = dynamics.specific_energy(st[:, :3], st[:, 3:], use_j2=use_j2)
    assert np.max(np.abs((e - e[0]) / e[0])) < 1e-9


def test_angular_momentum_conserved_two_body():
    r0, v0 = leo_state()
    st = dynamics.propagate(r0, v0, np.linspace(0, 86400, 500), use_j2=False)
    h = np.cross(st[:, :3], st[:, 3:])
    assert np.allclose(h, h[0], rtol=1e-9)


def test_circular_orbit_returns_after_one_period():
    r0, v0 = leo_state()
    period = 2 * np.pi * np.sqrt(np.linalg.norm(r0) ** 3 / MU)
    st = dynamics.propagate(r0, v0, np.array([0.0, period]), use_j2=False)
    assert np.linalg.norm(st[-1, :3] - r0) < 1e-3   # km


def test_j2_axial_component_of_h_conserved():
    r0, v0 = leo_state()
    st = dynamics.propagate(r0, v0, np.linspace(0, 86400, 500), use_j2=True)
    hz = np.cross(st[:, :3], st[:, 3:])[:, 2]
    assert np.allclose(hz, hz[0], rtol=1e-9)


def test_curtis_example_4_7_coe_to_rv():
    r, v = dynamics.coe_to_rv(80000, 1.4, *np.radians([30, 40, 60, 30]))
    assert np.allclose(r, [-4040, 4815, 3629], atol=1.0)
    assert np.allclose(v, [-10.39, -4.772, 1.744], atol=0.01)


def test_sgp4_vallado_reference_case():
    """Truth data: Vallado's published SGP4 verification output, NORAD 00005 at t=0."""
    l1 = "1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753"
    l2 = "2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667"
    e, r, v = Satrec.twoline2rv(l1, l2).sgp4_tsince(0.0)
    assert e == 0
    assert np.allclose(r, [7022.46529266, -1400.08296755, 0.03995155], atol=1e-6)
    assert np.allclose(v, [1.893841015, 6.405893759, 4.534807250], atol=1e-8)


def test_parse_tle_handles_names_and_blank_lines():
    text = "\nISS (ZARYA)\n1 25544U ...\n2 25544 ...\n\n1 00005U ...\n2 00005 ...\n"
    assert [n for n, _, _ in parse_tle(text)] == ["ISS (ZARYA)", "UNKNOWN"]


def test_load_omm_accepts_six_digit_catalog_numbers():
    from sgp4.exporter import export_omm
    from sda.data import load_omm
    l1 = "1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753"
    l2 = "2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667"
    rec = export_omm(Satrec.twoline2rv(l1, l2), "TEST OBJECT")
    rec["NORAD_CAT_ID"] = 100123
    (name, sat), = load_omm([rec])
    assert name == "TEST OBJECT" and sat.satnum == 100123