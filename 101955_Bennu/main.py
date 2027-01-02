"""Bennu: measuring Yarkovsky drift from optical + radar astrometry + 2060 encounter.

Reproduces the bennu explore-mode scenario from
https://empyrean-dynamics.com/explore/bennu.

Run:
    pip install empyrean
    python 101955_Bennu/main.py

What it does:
    1. Pulls Bennu's MPC optical astrometry plus the Arecibo/Goldstone
       radar delay/Doppler record (1999, 2005, 2011 apparitions), the
       ranging data that anchored the classic Yarkovsky detection
       (Chesley et al. 2014).
    2. Measures the drift in one fit: a state-only fit of the 1999-2000
       discovery apparition supplies the starting orbit, then the state and
       the transverse Marsden coefficient A2 are solved from every optical and
       radar observation under wide, independent priors. A2 is recovered from
       the astrometry, not patched in from a published value, and is reported
       as the semi-major-axis drift in m/yr.
    3. Shows what that drift does to Bennu's position by 2035 and 2060.
    4. Propagates the FITTED orbit ~72 years (2011-2083) at 5-day
       cadence through the 2060 Earth encounter and the 2080 follow-up.
    5. Reads out the close-approach geometry and the projected B-plane
       3σ uncertainty at each Earth flyby.

    Verified run (empyrean 0.12.0-rc.0): a drift of -278.9 ± 1.5 m/yr, 2.0%
    weaker than JPL's and 3.8σ from it. The README explains most of the gap.

Authoritative cross-checks:
    - Semi-major-axis drift -284.6 ± 0.2 m/yr            (Farnocchia 2021)
    - 2060-09-23, geocentric 749,162 km                  (JPL CAD)
    - Cumulative impact probability through 2300: 1/1750 (Farnocchia 2021)
"""

from __future__ import annotations

# empyrean:snippet:start
import empyrean
import numpy as np
from empyrean import (
    CartesianCovariance,
    CartesianOrbits,
    CovarianceKind,
    Epochs,
    Frame,
    JointFunctional,
    JointProvenance,
    JointQuality,
    KeplerianOrbits,
    NonGravParams,
    ODConfig,
    Origin,
    PackedJoint,
    PackedJoints,
    SolveFor,
    SolveForParams,
    TimeScale,
    UncertaintyMethod,
    transform_orbits,
)

AU_M = 149_597_870_700.0  # the astronomical unit, m
GM_SUN = 2.9591220828411956e-04  # au^3/d^2 (DE440)


def _prior_joint(state6, param_vars, present_bits):
    """Block-diagonal refine prior: a state 6x6 plus one diagonal
    prior variance per parameter axis (zero cross terms). The Marsden / DT /
    AMRAT prior rides the orbit's one packed joint now (bit 0=A1, 1=A2, 2=A3,
    3=DT, 4=AMRAT). The removed ``NonGravParams.covariance`` /
    ``SRPParams.amrat_variance`` columns are gone."""
    width = 6 + len(param_vars)
    full = np.zeros((width, width), dtype=np.float64)
    full[:6, :6] = np.asarray(state6, dtype=np.float64)
    for k, v in enumerate(param_vars):
        full[6 + k, 6 + k] = v
    tri = [full[i, j] for i in range(width) for j in range(i + 1)]
    return PackedJoint(
        layout_present=present_bits,
        layout_considered=0,
        layout_marginalized=0,
        width=width,
        tri=np.asarray(tri, dtype=np.float64),
        kind=CovarianceKind.LINEAR,
        quality=JointQuality.POSITIVE_DEFINITE,
        cov_rank=0,
        cov_null_axes=0,
        cov_min_eig_corr=float("nan"),
        functional=JointFunctional.STATE,
        provenance=JointProvenance.DERIVED,
        asserted_source=None,
    )


def drift_per_a2(orbit) -> float:
    """Semi-major-axis drift in m/yr per unit A2 (au/d^2), for an r^-2 law.

    The orbit average of Gauss's equation for a transverse acceleration
    A2 (1 au / r)^2 is da/dt = 2 A2 / (n a^2 (1 - e^2)), a in au
    (Farnocchia et al. 2013).
    """
    k = transform_orbits(
        orbit, KeplerianOrbits, frame=Frame.ECLIPTICJ2000, origin=Origin.SUN
    ).orbits.coordinates.table
    a, e = k.column("a")[0].as_py(), k.column("e")[0].as_py()
    n = GM_SUN**0.5 / a**1.5
    return 2.0 / (n * a**2 * (1.0 - e**2)) * 365.25 * AU_M


def main() -> None:
    empyrean.initialize()

    # ── 1. Optical astrometry (MPC) + radar astrometry (JPL) ────────
    # The MPC carries optical only; asteroid radar is a JPL SSD product,
    # queried separately and folded into the same fit. Bennu's 29
    # delay/Doppler measurements from Arecibo and Goldstone (1999, 2005,
    # 2011) are what pinned its semimajor-axis drift. Radar ranging
    # measures the line-of-sight distance at the ~100 m level, which two
    # decades of Yarkovsky drift dwarfs.
    obs = empyrean.query_observations(["101955"])
    radar = empyrean.query_radar(["101955"])
    print(f"{len(obs)} optical + {len(radar)} radar (delay/Doppler)")

    # ── 2a. Anchor: state fit on the discovery apparition + radar ───
    # A state-only fit over the FULL arc would silently absorb the
    # Yarkovsky drift into the epoch state (aliasing the very signal we
    # want to measure), so the anchor uses only the 1999-2000 discovery
    # apparition (short enough that the drift is negligible) with its
    # radar ranging pinning the line-of-sight distance at the ~100 m
    # level.
    years = [t[:4] for t in obs.table.column("obs_time").to_pylist()]
    short = obs.take(np.nonzero(np.array([y in ("1999", "2000") for y in years]))[0])
    r_years = [t[:4] for t in radar.table.column("obs_time").to_pylist()]
    radar_short = radar.take(
        np.nonzero(np.array([y in ("1999", "2000") for y in r_years]))[0]
    )
    anchor = empyrean.determine(
        short,
        radar=radar_short if len(radar_short) else None,
        config=ODConfig(solve_for=SolveForParams.STATE_ONLY),
    ).single()
    print(
        f"Anchor (1999-2000, {len(short)} optical + {len(radar_short)} radar): "
        f"chi2/dof {anchor.summary.reduced_chi2:.2f}"
    )

    # ── 2b. Measure: one joint state + A2 fit of every observation ──
    # The anchor supplies the starting orbit and nothing else. Its own
    # covariance already holds the 1999-2000 observations, so carrying it in
    # as the prior would count them twice. The priors here are wide and
    # independent instead: 1e-4 au and 1e-6 au/d on the state, 1e-12 au/d^2
    # (~20x the signal) on A2.
    # Bennu's arc constrains the TRANSVERSE component, so A2 alone is solved,
    # from a zero start; A1 and A3 are held at zero. "inverse_square" is the
    # exact r^-2 law. The A2 prior rides the orbit's one packed joint (bit 1).
    state_prior = np.diag([1e-4**2] * 3 + [1e-6**2] * 3)
    primed = CartesianOrbits.from_kwargs(
        orbit_id=["101955"],
        object_id=["101955"],
        coordinates=anchor.orbit.coordinates.set_column(
            "covariance", CartesianCovariance.from_matrix(state_prior[None])
        ),
        non_grav=NonGravParams.from_kwargs(
            a1=[0.0], a2=[0.0], a3=[0.0], model=["inverse_square"]
        ),
        covariance=PackedJoints.from_joints(
            [_prior_joint(state_prior, [1e-12**2], present_bits=0b010)]
        ),
    )
    # Name what the solve does with each Marsden coefficient (A1, A2, A3).
    cfg = ODConfig(solve_for_flags=SolveFor(marsden=["fixed", "solved", "fixed"]))
    result = empyrean.refine(primed, obs, radar=radar, config=cfg)
    s = result.summary
    print(f"Converged:  {result.converged}")
    print(f"chi2/dof:   {s.reduced_chi2:.3f}")
    print(f'RMS:        RA·cos(d) {s.rms_ra_arcsec:.3f}"  Dec {s.rms_dec_arcsec:.3f}"')
    print(f"Selected:   {s.num_selected}/{s.num_obs}")

    # The tagged solved covariance names each fitted parameter's slot.
    # Read σ_A2 from the A2 row rather than guessing at column order.
    a2 = result.orbit.non_grav.a2.to_numpy(zero_copy_only=False)[0]
    sc = result.solved_covariance
    a2_row = sc.marsden_slots[1]  # (A1, A2, A3)
    a2_sigma = float(sc.matrix[a2_row, a2_row]) ** 0.5
    print(f"Fitted A2 (≈ Yarkovsky) = {a2:.3e} +/- {a2_sigma:.1e} au/d^2")
    # A2's value depends on the assumed fall-off with distance, the
    # semi-major-axis drift does not, so the drift is what compares across
    # solutions.
    per_a2 = drift_per_a2(result.orbit)
    print(
        f"Semi-major-axis drift   = {a2 * per_a2:.1f} +/- {a2_sigma * per_a2:.1f} m/yr"
    )
    print("Reference               = -284.6 +/- 0.2 m/yr   (Farnocchia 2021, with")
    print("                          OSIRIS-REx tracking)")

    # ── 3. Propagate the fitted orbit ~72 years (2011 → 2083) ───────
    # The orbit carries its fitted covariance and non-grav model, so the
    # 2060/2080 uncertainty story below is traceable to the astrometry.
    # 5-day cadence renders smoothly at planet-radius zoom; coarser
    # cadences give piecewise-linear trajectory artifacts at Earth
    # close approach.
    epochs = Epochs.from_kwargs(
        mjd=[55562.0 + 5.0 * i for i in range(5289)],
        scale=TimeScale.TDB.value,
    )
    prop = empyrean.propagate(
        result.orbit,
        epochs,
        uncertainty_method=UncertaintyMethod.SECOND_ORDER,
    )

    # What the drift does to Bennu's position: the same fitted state with A2
    # set to zero, compared at two dates. The semi-major axis shrinks steadily,
    # so the along-track offset first grows with the square of the time; later
    # passes by the Earth then reshape it, and by 2060 it has changed sign.
    no_drift = CartesianOrbits.from_kwargs(
        orbit_id=["101955, A2 = 0"],
        object_id=["101955"],
        coordinates=result.orbit.coordinates,
    )
    dates = Epochs.from_mjd([64328.0, 73700.0], scale=TimeScale.TDB.value)
    x_fit, x_none = (
        np.array(
            [
                empyrean.propagate(o, dates)
                .states.coordinates.table.column(q)
                .to_pylist()
                for q in ("x", "y", "z", "vx", "vy", "vz")
            ]
        )
        for o in (result.orbit, no_drift)
    )
    print(
        "\nAlong-track offset from the drift (fit, minus the same state with A2 = 0):"
    )
    for i, date in enumerate(("2035-01-01", "2060-08-29")):
        v = x_fit[3:, i]
        along_km = (x_fit - x_none)[:3, i] @ v / np.linalg.norm(v) * AU_M / 1000.0
        print(f"  {date}  {along_km:>+6.0f} km")

    # ── 4. Close approaches detected inline ─────────────────────────
    print("\nClose approaches (empyrean):")
    p = prop.events.periapses
    bodies = p.body.to_pylist()
    epochs_p = p.epochs.mjd.to_numpy(zero_copy_only=False)
    dists = p.distance_km.to_numpy(zero_copy_only=False)
    for i in range(len(p)):
        print(f"  {bodies[i]:6s}  MJD {epochs_p[i]:.3f}  {dists[i]:>12.0f} km")
    print("Reference (JPL CAD nominal):")
    print("  Earth   MJD 73725 (2060-09-23)   ~750,000 km")

    # ── 5. B-plane geometry at each Earth encounter ─────────────────
    # Gravitational covariance amplification at close approach made
    # quantitative: the 2060 3σ ellipse (now traceable to the
    # fitted covariance) inflates by orders of magnitude through the flyby.
    # The growth factor is computed live below.
    b_planes = empyrean.compute_b_planes(
        result.orbit,
        end_epoch=Epochs.from_mjd(
            [epochs.mjd.to_numpy(zero_copy_only=False)[-1]], scale=TimeScale.TDB.value
        ),
        methods=[UncertaintyMethod.SECOND_ORDER],
        body_filter=["Earth"],
    ).b_planes
    print("\nEarth B-plane geometry (empyrean):")
    body = b_planes.body.to_pylist()
    bp_epochs = b_planes.epochs.mjd.to_numpy(zero_copy_only=False)
    bmag = b_planes.b_mag_km.to_numpy(zero_copy_only=False)
    sm = b_planes.semi_major_3sig_km.to_numpy(zero_copy_only=False)
    for i in range(len(b_planes)):
        if body[i] == "Earth":
            print(
                f"  MJD {bp_epochs[i]:.3f}  |B| = {bmag[i]:>10.0f} km  "
                f"3-sigma semi-major = {sm[i]:>8.1f} km"
            )
    earth_sm = [sm[i] for i in range(len(b_planes)) if body[i] == "Earth"]
    if len(earth_sm) >= 2:
        print(
            f"(2060 B-plane uncertainty input to any downstream resonant-return analysis; "
            f"3-sigma ellipse grows {earth_sm[1] / earth_sm[0]:.0f}x by 2080.)"
        )


# empyrean:snippet:end


if __name__ == "__main__":
    main()
