# Space Domain Awareness Pipeline

![tests](https://github.com/dpearyer/sda-pipeline/actions/workflows/tests.yml/badge.svg)

A Python pipeline that propagates 709 cataloged objects from public CelesTrak data, validates a custom two-body + J2 propagator against SGP4, and screens the International Space Station for close approaches.

## Results

**A single physics term (J2) cuts 24-hour prediction error by ~490×.** Starting from the same initial state, a two-body propagator drifted 1,119 km from SGP4 in 24 hours. Adding the J2 perturbation reduced that to 2.3 km.

![Position error vs SGP4](plots/error_growth.png)

| Error at 24 h (km) | Radial | In-track | Cross-track | Total |
| --- | ---: | ---: | ---: | ---: |
| Two-body | −82.6 | −1,018.2 | 457.4 | 1,119 |
| Two-body + J2 | −0.34 | −2.24 | −0.17 | 2.3 |

What the error breakdown shows:

- **The two-body cross-track error is J2 nodal regression.** J2 rotates the ISS orbit plane westward ~5°/day. The predicted peak cross-track offset is r · sin(i) · ΔΩ ≈ 6,790 km × 0.78 × 0.087 rad ≈ 460 km. Measured: 457 km.
- **The two-body in-track error is a timing error.** At the ISS's 51.6° inclination, J2 speeds up motion along the orbit; that accounts for roughly 500 km/day of the in-track lag. The remainder comes from the slightly wrong period that two-body infers from an initial state that already includes J2.
- **Drag is the largest piece of the remaining J2 error.** About 85% of the residual is in-track, which matches a missing drag force: drag lowers the orbit, a lower orbit moves faster, and the real ISS pulls ahead. Disabling drag in SGP4 (B* = 0) cut the residual from 2.27 km to 0.99 km. The last ~1 km comes from higher-order gravity terms (J3, J4) and SGP4's analytic approximations.

### ISS conjunction screening (24 h from the 2026-12-04 ISS element epoch)

| NORAD ID | Object | Miss distance | TCA (UTC) | Relative speed |
| --- | --- | ---: | --- | ---: |
| 36441 | COSMOS 2251 DEB | 65.99 km | 2026-12-04 18:32:56 | 13.12 km/s |
| 36441 | COSMOS 2251 DEB | 261.74 km | 2026-12-04 17:46:07 | 13.00 km/s |
| 36441 | COSMOS 2251 DEB | 383.99 km | 2026-12-04 19:20:10 | 13.01 km/s |

All three encounters are the same object, debris fragment 36441 from the 2009 Iridium 33–Cosmos 2251 collision. Its closest pass was 66 km. The ~13 km/s relative speed reflects a steep crossing between the ISS (51.6° inclination) and Cosmos 2251 debris (~74°). The passes are ~47 minutes apart, half an orbit, because two crossing orbits meet at two opposite points each revolution.

![ISS ground track](plots/ground_track.png)

## How it works

1. **Data** (`src/sda/data.py`). Downloads CelesTrak groups `stations`, `cosmos-2251-debris` and `iridium-33-debris` in OMM JSON format, cached locally. OMM is used instead of TLE text because objects cataloged since July 2026 have 6-digit NORAD numbers that the TLE format cannot carry.
2. **SGP4 propagation and frames** (`src/sda/propagate.py`). Propagates every object at 60 s steps over 24 h with the vectorized `sgp4` library (TEME frame). Skyfield converts TEME to GCRS (inertial) and ITRS (Earth-fixed) for the ground track.
3. **Custom propagator** (`src/sda/dynamics.py`). Cowell's method: Newtonian gravity plus the J2 acceleration, integrated with SciPy's `solve_ivp` (DOP853, rtol 1e-10). Uses WGS-72 constants to match SGP4.

   ```
   a_J2 = (3/2) · J2 · μ · R_E² / r⁵ · [ x(5z²/r² − 1),  y(5z²/r² − 1),  z(5z²/r² − 3) ]
   ```

4. **Conjunction screening** (`src/sda/conjunction.py`). Three passes, cheapest first: an apogee/perigee altitude filter; a coarse distance sweep at 60 s steps to find local minima; then bounded Brent optimization (`scipy.optimize.minimize_scalar`) to refine time and distance of closest approach to ~1 ms. Objects docked to the primary (e.g. the POISK module on the ISS) are excluded.

## Validation

10 automated tests (`pytest`), run on every push by GitHub Actions:

| Test | What it proves | Pass criterion |
| --- | --- | --- |
| Energy conserved, two-body and J2 | Integrator and force models are consistent | Relative drift < 1e-9 over 24 h |
| Angular momentum conserved, two-body | Gravity is a central force | Constant to 1e-9 |
| h_z conserved with J2 | J2 is axisymmetric | Constant to 1e-9 |
| Return after one period | Circular orbit closes | Within 1 m |
| Curtis Example 4.7 | Orbital elements → state vector | r within 1 km, v within 0.01 km/s |
| Vallado SGP4 reference case | SGP4 setup matches published truth data | Within 1 mm |
| Crossing-orbit conjunction | Screening finds a built-in near miss | Miss < 1 km, TCA within 5 s |
| TLE parsing, OMM with 6-digit ID | Data loading handles both formats | Expected names and IDs |

## Limitations

- **Data accuracy.** SGP4 positions from public element sets are good to roughly 1 km at epoch and degrade by a few km per day. A miss distance of a few km is within that uncertainty.
- **Miss distance, not probability.** Operational screening uses probability of collision, which needs each object's position covariance. Public element sets don't include covariance.
- **Physics left out of the custom propagator.** No drag, no J3+ gravity terms, no Sun/Moon gravity.
- **Frame shortcut.** The SGP4 comparison treats TEME as inertial, which is accurate enough over 24 hours.

## How to run

```bash
git clone https://github.com/dpearyer/sda-pipeline.git
cd sda-pipeline
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
python scripts/run_pipeline.py   # downloads data, writes plots/ and conjunctions.csv
pytest -v
```

Requires Python 3.10+. Downloads are cached in `data/` to respect [CelesTrak's usage policy](https://celestrak.org/usage-policy.php); pass `force=True` to `fetch_gp` to refresh.

## References

- H. D. Curtis, *Orbital Mechanics for Engineering Students*, chapters 1–4 and orbital perturbations.
- D. A. Vallado, P. Crawford, R. Hujsak, T. S. Kelso, *Revisiting Spacetrack Report #3*, AIAA 2006-6753.
- [CelesTrak GP data formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
- [sgp4](https://pypi.org/project/sgp4/) and [Skyfield](https://rhodesmill.org/skyfield/) Python libraries.