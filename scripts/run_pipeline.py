from sgp4.conveniences import sat_epoch_datetime
from sda import data, propagate, dynamics, conjunction
import numpy as np
import matplotlib.pyplot as plt
from datetime import timedelta


# Step 1: load data
records = []
for group in ["stations", "cosmos-2251-debris", "iridium-33-debris"]:
    records += data.fetch_gp(group)
sats = data.load_omm(records)
print(f"loaded {len(sats)} objects")

# Step 2: propagate
i_iss = next(i for i, (_, s) in enumerate(sats) if s.satnum == 25544)
iss_name, iss = sats[i_iss]
ep = sat_epoch_datetime(iss)
start = (ep.year, ep.month, ep.day, ep.hour, ep.minute, ep.second + ep.microsecond / 1e6)
jd, fr, t_s = propagate.time_grid(start, hours=24, step_s=60)
r, v, err = propagate.propagate_teme(sats, jd, fr)
print(r.shape, err.any(axis=1).sum(), "failures")

# ISS altitude should sit around 400-420 km
alt = np.linalg.norm(r[i_iss], axis=1) - 6378.135
print(f"ISS altitude: {alt.min():.0f}-{alt.max():.0f} km")

# ground track: TEME -> ITRS via Skyfield, first 3 hours
_, _, lat, lon = propagate.to_gcrs_and_itrs(iss, start, t_s[:181])
plt.figure(figsize=(8, 4))
plt.scatter(lon, lat, s=2)
plt.xlim(-180, 180); plt.ylim(-90, 90)
plt.xlabel("Longitude (deg)"); plt.ylabel("Latitude (deg)")
plt.title(f"{iss_name} ground track, first 3 h")
plt.grid(alpha=0.3)
plt.savefig("plots/ground_track.png", dpi=150)


r_sgp4, v_sgp4 = r[i_iss], v[i_iss]
st_2b = dynamics.propagate(r_sgp4[0], v_sgp4[0], t_s, use_j2=False)
st_j2 = dynamics.propagate(r_sgp4[0], v_sgp4[0], t_s, use_j2=True)
err_2b = np.linalg.norm(st_2b[:, :3] - r_sgp4, axis=1)
err_j2 = np.linalg.norm(st_j2[:, :3] - r_sgp4, axis=1)

fig, ax = plt.subplots(figsize=(8, 4.5))
ax.semilogy(t_s[1:] / 3600, err_2b[1:], label="Two-body")
ax.semilogy(t_s[1:] / 3600, err_j2[1:], label="Two-body + J2")
ax.set_xlabel("Hours since epoch"); ax.set_ylabel("Position difference from SGP4 (km)")
ax.legend(); ax.grid(alpha=0.3)
fig.savefig("plots/error_growth.png", dpi=150)

def ric(dr, r_ref, v_ref):
    """Project position errors onto radial, in-track, cross-track axes."""
    R = r_ref / np.linalg.norm(r_ref, axis=1, keepdims=True)
    C = np.cross(r_ref, v_ref); C /= np.linalg.norm(C, axis=1, keepdims=True)
    I = np.cross(C, R)
    return np.stack([np.sum(dr * R, 1), np.sum(dr * I, 1), np.sum(dr * C, 1)], axis=1)

ric_2b = ric(st_2b[:, :3] - r_sgp4, r_sgp4, v_sgp4)
ric_j2 = ric(st_j2[:, :3] - r_sgp4, r_sgp4, v_sgp4)
print("24 h two-body R/I/C:", ric_2b[-1].round(1))
print("24 h J2       R/I/C:", ric_j2[-1].round(2))


cands = conjunction.apogee_perigee_filter(iss, sats)
hits = conjunction.screen(iss_name, iss, cands, jd, fr, t_s)
for h in hits[:10]:
    tca = ep + timedelta(seconds=h["tca_s"])
    print(f"{h['secondary']:<24} {h['miss_km']:8.2f} km  {tca:%Y-%m-%d %H:%M:%S}  {h['rel_speed_kms']:.2f} km/s")
    
# Step 4: conjunction screening
cands = conjunction.apogee_perigee_filter(iss, sats)
hits = conjunction.screen(iss_name, iss, cands, jd, fr, t_s)

# ranked output (replaces the old for-loop)
sat_by_id = {s.satnum: s for _, s in sats}
for h in hits[:10]:
    tca = ep + timedelta(seconds=h["tca_s"])
    age_d = (tca - sat_epoch_datetime(sat_by_id[h["norad_id"]])).total_seconds() / 86400
    print(f"{h['norad_id']:>6} {h['secondary']:<20} {h['miss_km']:7.2f} km  "
          f"{tca:%H:%M:%S}  {h['rel_speed_kms']:.2f} km/s  data age {age_d:.1f} d")
    
# ---- README numbers ------------------------------------------------------
from sgp4 import omm
from sgp4.api import Satrec
from sgp4.exporter import export_omm

# 1. J2 error with drag turned off in SGP4
rec = export_omm(iss, iss_name)
rec["BSTAR"] = 0.0
iss_nodrag = Satrec()
omm.initialize(iss_nodrag, rec)
_, r_nd, _ = iss_nodrag.sgp4_array(jd, fr)
err_j2_nd = np.linalg.norm(st_j2[:, :3] - r_nd, axis=1)
print(f"\nJ2 error at 24 h: with drag {err_j2[-1]:.2f} km, drag off {err_j2_nd[-1]:.2f} km")

# 2. NORAD IDs for the conjunction table
print("\nConjunction table rows:")
for h in hits[:3]:
    tca = ep + timedelta(seconds=h["tca_s"])
    print(f"| {h['norad_id']} | {h['secondary']} | {h['miss_km']:.2f} km "
          f"| {tca:%Y-%m-%d %H:%M:%S} | {h['rel_speed_kms']:.2f} km/s |")