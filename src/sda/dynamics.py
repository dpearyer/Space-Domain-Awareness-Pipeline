"""Step 3: two-body + J2 propagator. Units: km, s, km/s. WGS-72 constants."""
import numpy as np
from scipy.integrate import solve_ivp

MU = 398600.8       # km^3/s^2
R_E = 6378.135      # km
J2 = 1.082616e-3


def accel_two_body(r):
    rn = np.linalg.norm(r)
    return -MU * r / rn**3


def accel_j2(r):
    x, y, z = r
    rn = np.linalg.norm(r)
    k = 1.5 * J2 * MU * R_E**2 / rn**5
    zz = 5.0 * z**2 / rn**2
    return k * np.array([x * (zz - 1.0), y * (zz - 1.0), z * (zz - 3.0)])


def rhs(t, state, use_j2=True):
    r, v = state[:3], state[3:]
    a = accel_two_body(r)
    if use_j2:
        a = a + accel_j2(r)
    return np.concatenate([v, a])


def propagate(r0, v0, t_eval, use_j2=True, rtol=1e-10, atol=1e-12):
    """Integrate from t=0 to t_eval[-1]; returns (n_times, 6) states."""
    sol = solve_ivp(rhs, (0.0, t_eval[-1]), np.concatenate([r0, v0]),
                    method="DOP853", t_eval=t_eval, rtol=rtol, atol=atol, args=(use_j2,))
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y.T


def specific_energy(r, v, use_j2=False):
    """Specific orbital energy (km^2/s^2). With use_j2, adds the J2 potential term,
    which makes energy a conserved quantity in the J2 problem too."""
    r, v = np.atleast_2d(r), np.atleast_2d(v)
    rn = np.linalg.norm(r, axis=1)
    e = 0.5 * np.sum(v**2, axis=1) - MU / rn
    if use_j2:
        sin2 = (r[:, 2] / rn) ** 2
        e = e + (MU / rn) * J2 * (R_E / rn) ** 2 * 0.5 * (3 * sin2 - 1)
    return e


def coe_to_rv(h, ecc, inc, raan, argp, nu):
    """Classical orbital elements -> r, v (Curtis Algorithm 4.5). Radians; h in km^2/s."""
    r_pf = (h**2 / MU) / (1 + ecc * np.cos(nu)) * np.array([np.cos(nu), np.sin(nu), 0.0])
    v_pf = (MU / h) * np.array([-np.sin(nu), ecc + np.cos(nu), 0.0])
    cO, sO, ci, si, cw, sw = (np.cos(raan), np.sin(raan), np.cos(inc),
                              np.sin(inc), np.cos(argp), np.sin(argp))
    Q = np.array([
        [cO * cw - sO * sw * ci, -cO * sw - sO * ci * cw,  sO * si],
        [sO * cw + cO * ci * sw, -sO * sw + cO * ci * cw, -cO * si],
        [si * sw,                 si * cw,                  ci],
    ])
    return Q @ r_pf, Q @ v_pf