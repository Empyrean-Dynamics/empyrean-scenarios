"""67P/Churyumov-Gerasimenko: fitting the outgassing time delay DT.

Reproduces the 67p explore-mode scenario from
https://empyrean-dynamics.com/explore/67p.

Run:
    pip install empyrean
    python 67P_Churyumov-Gerasimenko/main.py

What it does:
    1. Queries JPL SBDB for 67P: the orbit, the Marsden A1, A2 and A3, the
       water-ice g(r) constants, and the outgassing time delay DT, the number
       of days by which the peak of the sublimation-driven acceleration lags
       perihelion (thermal inertia carries the activity past the sub-solar
       maximum). This is the seed of the fit and the reference it is
       compared with.
    2. Primes the orbit with wide, independent priors on the state, A1, A2, A3
       and DT. JPL's own covariance is not the prior: it already holds these
       observations.
    3. Fits all ten parameters to the optical astrometry over the arc of JPL's
       solution.
    4. Compares A1, A2, A3 and DT with JPL's values, in combined sigma.

Verified run (empyrean 0.12.0-rc.0, 9,800 optical observations, 9,564 used):
DT = 48.96 +/- 1.33 d against JPL's 45.67 +/- 1.18 d, and all four parameters
within 2.0 combined sigma of JPL's.

DT is fitted by `refine`, from an orbit that declares a prior on it, and not by
a cold `determine`, which refuses it by name.
"""

from __future__ import annotations

# empyrean:snippet:start
import empyrean
import numpy as np
from empyrean import (
    CartesianCovariance,
    CartesianOrbits,
    CovarianceKind,
    JointFunctional,
    JointProvenance,
    JointQuality,
    ODConfig,
    PackedJoint,
    PackedJoints,
    SolveFor,
    transform_orbits,
)


def prior_joint(sigmas):
    """The fit's prior: independent 1 sigma on the state, A1, A2, A3 and DT."""
    full = np.diag(np.square(sigmas))
    tri = [full[i, j] for i in range(len(full)) for j in range(i + 1)]
    return PackedJoint(
        layout_present=0b1111,  # the A1, A2, A3 and DT axes
        layout_considered=0,
        layout_marginalized=0,
        width=len(full),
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


# The arc of JPL's solution K284/1 (2026-09-04), as UTC times: 2008-06-01 to
# 2025-06-21, 8,610 observations used.
FIRST_NIGHT = "2008-06-01"
LAST_NIGHT = "2025-06-21T23:59"
# JPL's 1 sigma on the four parameters (SBDB): au/d^2 for A1, A2, A3; days for DT.
JPL_SIGMA = (1.321e-11, 2.921e-12, 1.147e-11, 1.18)
# Priors, 1 sigma, wide on every axis: 1e-4 au and 1e-6 au/d on the state, 1e-9
# au/d^2 on A1, A2 and A3 (the size of A1 itself) and 20 d on DT. JPL's own
# covariance is not used as the prior: it already holds these observations, and
# the fit would count them twice.
STATE_SIGMA = (1e-4, 1e-4, 1e-4, 1e-6, 1e-6, 1e-6)
A_SIGMA = (1e-9, 1e-9, 1e-9)
DT_SIGMA = 20.0


def main() -> None:
    empyrean.initialize()

    # -- 1. JPL's solution: the seed and the reference ------------------
    # SBDB ships the Marsden A1, A2, A3, the water-ice g(r) constants and the
    # outgassing delay DT, all on the orbit.
    sbdb = empyrean.query_sbdb(["67P"])
    ng = sbdb.non_grav
    jpl = [float(getattr(ng, n).to_numpy()[0]) for n in ("a1", "a2", "a3", "dt")]
    print("JPL SBDB solution (the seed and the reference):")
    for name, v, sg in zip(("A1", "A2", "A3"), jpl, JPL_SIGMA):
        print(f"  {name} = {v:.3e} +/- {sg:.1e} au/d^2")
    print(f"  DT = {jpl[3]:.2f} +/- {JPL_SIGMA[3]:.2f} d")

    # -- 2. Prime the orbit with the priors ----------------------------
    # DT is fitted by refine, from an orbit that declares a prior on it. The
    # solve is Cartesian, so move the seed out of SBDB's cometary elements.
    sigmas = (*STATE_SIGMA, *A_SIGMA, DT_SIGMA)
    cart = transform_orbits(sbdb, CartesianOrbits).orbits
    state_prior = np.diag(np.square(STATE_SIGMA))
    primed = CartesianOrbits.from_kwargs(
        orbit_id=sbdb.orbit_id.to_pylist(),
        object_id=sbdb.object_id.to_pylist(),
        coordinates=cart.coordinates.set_column(
            "covariance", CartesianCovariance.from_matrix(state_prior[None])
        ),
        non_grav=ng,
        covariance=PackedJoints.from_joints([prior_joint(sigmas)]),
    )

    # -- 3. Fit the state, A1, A2, A3 and DT over JPL's arc -------------
    obs = empyrean.query_observations(["67P"])
    obs = obs.apply_mask(
        [FIRST_NIGHT <= t <= LAST_NIGHT for t in obs.obs_time.to_pylist()]
    )
    times = obs.obs_time.to_pylist()
    print(f"\n{len(obs)} optical observations, {min(times)[:10]} to {max(times)[:10]}")
    cfg = ODConfig(solve_for_flags=SolveFor(marsden="solved", dt="solved"))
    result = empyrean.refine(primed, obs, config=cfg)
    s = result.summary
    print(f"Converged:  {result.converged}")
    print(f"chi2/dof:   {s.reduced_chi2:.3f}")
    print(f'RMS:        RA.cos(d) {s.rms_ra_arcsec:.3f}"  Dec {s.rms_dec_arcsec:.3f}"')
    print(f"Selected:   {s.num_selected}/{s.num_obs}")

    # -- 4. Fitted parameters with 1 sigma, against JPL ------------------
    sc = result.solved_covariance
    fng = result.orbit.non_grav
    fit = [float(getattr(fng, n).to_numpy()[0]) for n in ("a1", "a2", "a3", "dt")]
    slots = [*sc.marsden_slots, sc.dt_slot]
    sig = [float(np.sqrt(sc.matrix[k, k])) for k in slots]
    print("\nFitted, with 1 sigma and the difference from JPL in combined sigma:")
    for name, v, sg, j, js in zip(("A1", "A2", "A3"), fit, sig, jpl, JPL_SIGMA):
        gap = (v - j) / np.hypot(sg, js)
        print(f"  {name} = {v:.3e} +/- {sg:.1e} au/d^2   {gap:+.2f}")
    gap = (fit[3] - jpl[3]) / np.hypot(sig[3], JPL_SIGMA[3])
    print(f"  DT = {fit[3]:.2f} +/- {sig[3]:.2f} d   {gap:+.2f}")


# empyrean:snippet:end


if __name__ == "__main__":
    main()
