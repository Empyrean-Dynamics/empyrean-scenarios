"""How the area-to-mass ratio moves the optical-only impact site.

Re-runs the scenario's final-arc fit with the solar-radiation-pressure
area-to-mass ratio held at a ladder of values, propagates each to the
Moon, and decomposes the miss against the LRO-located crater
(19.4759°N 266.7138°E) into along-track and cross-track components.
The optical arc leaves AMR nearly degenerate with the gravitational
signal (flat chi-square), and the impact site slides with it, mostly
along the track.

    python amr_sensitivity.py
"""

from __future__ import annotations

import math
from pathlib import Path

import empyrean
import numpy as np
from empyrean import (
    CartesianCoordinates,
    CartesianCovariance,
    CartesianOrbits,
    Epochs,
    Frame,
    ODConfig,
    Origin,
    OriginPolicy,
    OriginPolicyMode,
    PackedJoints,
    SolveFor,
    SRPParams,
    TimeScale,
    WeightingConfig,
    WeightingPreset,
)
from main import _prior_joint

HERE = Path(__file__).parent
CRATER = (19.4759, 266.7138)  # NASA LRO, imaged 2026-08-11/12
R_MOON = 1737.4


def main() -> None:
    empyrean.initialize()
    obs, _ = empyrean.read_ades(str(HERE / "astrometry.psv"))
    t = obs.obs_time.to_pylist()
    final_arc = obs.apply_mask(np.array([x >= "2026-07-23" for x in t]))
    od = ODConfig(
        origin=OriginPolicy(mode=OriginPolicyMode.EXPLICIT, origin=Origin.EARTH),
        weighting=WeightingConfig(
            preset=WeightingPreset.NONE, default_sigma_arcsec=0.3
        ),
    )
    fit = empyrean.determine(final_arc, config=od).single()
    end = Epochs.from_kwargs(mjd=[61258.0], scale=TimeScale.TDB.value)

    # Approach direction at the surface, from the nominal solved-AMR orbit.
    nominal = refine_fixed(fit, final_arc, od, 0.0029, solve=True)
    imp = empyrean.propagate(nominal.orbit, end).events.impacts
    t_imp = float(imp.epochs.mjd_tdb()[0])
    st = empyrean.propagate(
        nominal.orbit,
        Epochs.from_kwargs(mjd=[t_imp - 1 / 86400], scale=TimeScale.TDB.value),
    ).states.coordinates
    # The approach direction needs the state only, so leave its covariance behind.
    st = empyrean.transform_coordinates(
        st.set_column("covariance", CartesianCovariance.nulls(len(st))),
        CartesianCoordinates,
        frame=Frame.ICRF,
        origin=Origin.MOON,
    ).coordinates
    heading, descent = approach_direction(st, t_imp)
    print(
        f"approach at impact: travelling toward azimuth {heading:.1f}°, "
        f"descending at {descent:.1f}°\n"
    )
    print(
        "AMR (m²/kg)  impact site           along-track  cross-track  total   chi²/dof"
    )
    for amr in (0.0029, 0.0040, 0.0050, 0.0060, 0.0079, 0.0100):
        ref = refine_fixed(fit, final_arc, od, amr, solve=False)
        imp = empyrean.propagate(ref.orbit, end).events.impacts
        lat = float(imp.latitude_deg.to_numpy(zero_copy_only=False)[0])
        lon = float(imp.longitude_deg.to_numpy(zero_copy_only=False)[0]) % 360
        along, cross, total = decompose(lat, lon, heading)
        print(
            f"  {amr:.4f}     {lat:.4f}°N {lon:.4f}°E  {along:+6.2f} km   {cross:+6.2f} km"
            f"  {total:5.2f} km  {ref.summary.reduced_chi2:.3f}"
        )
    print(
        "\nEvery +0.001 m²/kg moves the site ~0.3 km back along the track while the fit\n"
        "quality barely changes: the optical arc cannot separate SRP from\n"
        "gravity. JPL #GA1A2/21 (370 measurements to Aug 4, including 3 radar\n"
        "Doppler points) breaks that degeneracy; CNEOS's terrain-aware nominal\n"
        "lands 0.2 km from the crater."
    )


def refine_fixed(fit, arc, od, amr, *, solve):
    # The same wide state prior as main.py, never the covariance of a fit to
    # these observations. The ratio is solved from a 1e-2 m^2/kg prior or held.
    state_prior = np.diag([1e-4**2] * 3 + [1e-5**2] * 3)
    joint = {}
    if solve:
        prior = _prior_joint(state_prior, [1e-4], present_bits=1 << 4)
        joint["covariance"] = PackedJoints.from_joints([prior])
    primed = CartesianOrbits.from_kwargs(
        orbit_id=fit.orbit.orbit_id.to_pylist(),
        object_id=fit.orbit.object_id.to_pylist(),
        coordinates=fit.orbit.coordinates.set_column(
            "covariance", CartesianCovariance.from_matrix(state_prior[None])
        ),
        srp=SRPParams.from_kwargs(amrat=[amr], cr=[1.0]),
        **joint,
    )
    cfg = ODConfig(
        solve_for_flags=SolveFor(amrat="solved" if solve else "fixed"),
        origin=od.origin,
        weighting=od.weighting,
    )
    return empyrean.refine(primed, arc, config=cfg)


def moon_pole(mjd_tdb) -> np.ndarray:
    """The Moon's north pole in ICRF, to about 0.1°: the largest terms of the
    IAU rotation model (Archinal et al. 2018)."""
    days = mjd_tdb - 51544.5
    node = math.radians(125.045 - 0.0529921 * days)
    ra = math.radians(269.9949 - 3.8787 * math.sin(node))
    dec = math.radians(66.5392 + 1.5419 * math.cos(node))
    return np.array(
        [math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)]
    )


def approach_direction(st, mjd_tdb) -> tuple[float, float]:
    """Azimuth of travel (degrees east of lunar north) and descent angle below
    the local horizon, from a Moon-centered ICRF state."""
    r = np.array([st.x[0].as_py(), st.y[0].as_py(), st.z[0].as_py()])
    v = np.array([st.vx[0].as_py(), st.vy[0].as_py(), st.vz[0].as_py()])
    up = r / np.linalg.norm(r)
    east = np.cross(moon_pole(mjd_tdb), up)
    east /= np.linalg.norm(east)
    north = np.cross(up, east)
    azimuth = math.degrees(math.atan2(np.dot(v, east), np.dot(v, north))) % 360
    descent = math.degrees(math.asin(-np.dot(v, up) / np.linalg.norm(v)))
    return azimuth, descent


def decompose(lat, lon, heading):
    """Miss from the crater in km: along the track (positive is too far) and
    across it (positive is to the right of travel)."""
    dn = math.radians(lat - CRATER[0]) * R_MOON
    de = math.radians(lon - CRATER[1]) * R_MOON * math.cos(math.radians(CRATER[0]))
    h = math.radians(heading)
    along = dn * math.cos(h) + de * math.sin(h)
    cross = -dn * math.sin(h) + de * math.cos(h)
    return along, cross, math.hypot(dn, de)


if __name__ == "__main__":
    main()
