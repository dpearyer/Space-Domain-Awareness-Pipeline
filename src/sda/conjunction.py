"""Step 4: screen one primary object against a catalog for close approaches."""
import numpy as np
from scipy.optimize import minimize_scalar
from sgp4.api import SatrecArray


def perigee_apogee_km(sat):
    a = sat.a * sat.radiusearthkm        # sat.a is in Earth radii
    return a * (1 - sat.ecco), a * (1 + sat.ecco)


def apogee_perigee_filter(primary, catalog, pad_km=50.0):
    p_lo, p_hi = perigee_apogee_km(primary)
    keep = []
    for name, s in catalog:
        lo, hi = perigee_apogee_km(s)
        if lo - pad_km <= p_hi and hi + pad_km >= p_lo:
            keep.append((name, s))
    return keep


def _distance_at(primary, secondary, jd0, fr0, t_s):
    fr = fr0 + t_s / 86400.0
    e1, r1, _ = primary.sgp4(jd0, fr)
    e2, r2, _ = secondary.sgp4(jd0, fr)
    if e1 or e2:
        return np.inf
    return float(np.linalg.norm(np.subtract(r1, r2)))


def screen(primary_name, primary, catalog, jd, fr, t_s, coarse_km=500.0, report_km=None, attached_km=5.0):
    """Coarse sweep on the time grid, then refine each local minimum.
    Returns a list of dicts sorted by miss distance."""
    others = [(n, s) for n, s in catalog if s.satnum != primary.satnum]
    arr = SatrecArray([primary] + [s for _, s in others])
    err, r, v = arr.sgp4(jd, fr)
    d = np.linalg.norm(r[1:] - r[0], axis=2)          # (n_others, n_times)
    d[err[1:] != 0] = np.inf
    # objects that never get more than attached_km away are docked to the primary
    attached = d.max(axis=1) < attached_km
    step = t_s[1] - t_s[0]
    results = []
    for i, (name, sat) in enumerate(others):
        if attached[i]:
            continue
        di = d[i]
        idx = np.where((di[1:-1] < di[:-2]) & (di[1:-1] <= di[2:])
                       & (di[1:-1] < coarse_km))[0] + 1
        for k in idx:
            res = minimize_scalar(
                lambda t: _distance_at(primary, sat, jd[0], fr[0], t),
                bounds=(t_s[k] - step, t_s[k] + step), method="bounded",
                options={"xatol": 1e-3})
            frt = fr[0] + res.x / 86400.0
            _, _, v1 = primary.sgp4(jd[0], frt)
            _, _, v2 = sat.sgp4(jd[0], frt)
            results.append({
                "primary": primary_name, "secondary": name, "norad_id": sat.satnum,
                "tca_s": res.x, "miss_km": res.fun,
                "rel_speed_kms": float(np.linalg.norm(np.subtract(v1, v2))),
            })
    results.sort(key=lambda x: x["miss_km"])
    if report_km is not None:
        results = [x for x in results if x["miss_km"] <= report_km]
    return results