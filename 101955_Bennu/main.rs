//! Bennu: measuring Yarkovsky drift from optical + radar astrometry + 2060 encounter.
//!
//! Rust twin of `101955_Bennu/main.py`. Reproduces the bennu explore-mode scenario
//! from <https://empyrean-dynamics.com/explore/bennu>.
//!
//! Run:
//! ```bash
//! cargo run --release --bin bennu
//! ```
//!
//! Authoritative cross-checks (printed inline):
//!   - Semi-major-axis drift -284.6 ± 0.2 m/yr           (Farnocchia 2021)
//!   - 2060-09-23, geocentric 749,162 km                 (JPL CAD)

// empyrean:snippet:start
use empyrean::{
    Context, Epoch, EventConfig, Frame, ODConfig, Observations, Orbit, Origin, ParamDisposition,
    PropagationConfig, Representation, SolveFor, SolveForParams, UncertaintyMethod,
    query_observations, query_radar,
};

const AU_M: f64 = 149_597_870_700.0; // the astronomical unit, m
const GM_SUN: f64 = 2.9591220828411956e-04; // au^3/d^2 (DE440)

/// Semi-major-axis drift in m/yr per unit A2 (au/d^2), for an r^-2 law.
///
/// The orbit average of Gauss's equation for a transverse acceleration
/// A2 (1 au / r)^2 is da/dt = 2 A2 / (n a^2 (1 - e^2)), a in au
/// (Farnocchia et al. 2013).
fn drift_per_a2(ctx: &Context, orbit: &Orbit) -> empyrean::Result<f64> {
    let k = ctx
        .transform_orbits(
            std::slice::from_ref(orbit),
            Representation::Keplerian,
            Frame::EclipticJ2000,
            Origin::Sun,
        )?
        .orbits;
    let [a, e, ..] = k.orbits[0].state.elements;
    let n = GM_SUN.sqrt() / a.powf(1.5);
    Ok(2.0 / (n * a * a * (1.0 - e * e)) * 365.25 * AU_M)
}

fn main() -> empyrean::Result<()> {
    let ctx = Context::from_data_dir(None)?;

    // ── 1. Optical astrometry (MPC) + radar astrometry (JPL) ────────
    // Bennu's 29 delay/Doppler measurements from Arecibo and Goldstone
    // (1999, 2005, 2011) pin the line-of-sight distance at the ~100 m
    // level. That ranging record underlies the classic Yarkovsky
    // detection (Chesley et al. 2014).
    let optical = query_observations(&["101955"], None)?;
    let radar = query_radar(&["101955"], None)?;
    println!(
        "{} optical + {} radar (delay/Doppler)",
        optical.len(),
        radar.len()
    );

    // ── 2a. Anchor: state fit on the discovery apparition + radar ───
    // A state-only fit over the FULL arc would silently absorb the
    // Yarkovsky drift into the epoch state (aliasing the very signal we
    // want to measure), so the anchor uses only the 1999-2000 discovery
    // apparition (short enough that the drift is negligible) with its
    // radar ranging.
    let short = optical.filter_by_epoch(None, Some(Epoch::from_mjd_tdb(51910.0)))?;
    let radar_short: Vec<_> = radar
        .iter()
        .filter(|r| r.obs_time.starts_with("1999") || r.obs_time.starts_with("2000"))
        .cloned()
        .collect();
    let anchor_obs = Observations::from_arrays(&short.iter().collect::<Vec<_>>(), &radar_short)?;
    let anchor = ctx
        .determine(
            &anchor_obs,
            None,
            &ODConfig {
                solve_for: SolveForParams::StateOnly,
                ..Default::default()
            },
        )?
        .into_single()?;
    println!(
        "Anchor (1999-2000, {} optical + {} radar): chi2/dof {:.2}",
        short.len(),
        radar_short.len(),
        anchor.summary.reduced_chi2
    );

    // ── 2b. Measure: one joint state + A2 fit of every observation ──
    // The anchor supplies the starting orbit and nothing else. Its own
    // covariance already holds the 1999-2000 observations, so carrying it in
    // as the prior would count them twice. The priors here are wide and
    // independent instead: 1e-4 au and 1e-6 au/d on the state, 1e-12 au/d^2
    // (~20x the signal) on A2.
    // Bennu's arc constrains the TRANSVERSE component, so A2 alone is solved,
    // from a zero start; A1 and A3 are held at zero. The g(r) is the exact
    // r^-2 law. The A2 prior rides the orbit's one packed joint (bit 1).
    let mut state_prior = [[0.0_f64; 6]; 6];
    for (i, row) in state_prior.iter_mut().enumerate() {
        row[i] = if i < 3 {
            1e-4_f64.powi(2)
        } else {
            1e-6_f64.powi(2)
        };
    }
    let mut primed = anchor
        .orbit
        .clone()
        .with_orbit_id("101955")
        .with_nongrav(0.0, 0.0, 0.0)
        .with_g_function(1.0, 1.0, 2.0, 0.0, 0.0)
        .with_covariance(prior_joint(state_prior, &[1e-12_f64.powi(2)], 0b010));
    primed.state.covariance = Some(state_prior);
    let full_obs = Observations::from_arrays(&optical.iter().collect::<Vec<_>>(), &radar)?;
    let result = ctx.refine(
        &primed,
        &full_obs,
        &ODConfig {
            // Name what the solve does with each coefficient (A1, A2, A3).
            solve_for: SolveForParams::Explicit(SolveFor {
                marsden: [
                    ParamDisposition::Fixed,
                    ParamDisposition::Solved,
                    ParamDisposition::Fixed,
                ],
                ..Default::default()
            }),
            ..Default::default()
        },
    )?;
    let s = &result.summary;
    println!("Converged:  {}", result.converged);
    println!("chi2/dof:   {:.3}", s.reduced_chi2);
    println!(
        "RMS:        RA·cos(d) {:.3}\"  Dec {:.3}\"",
        s.rms_ra_arcsec, s.rms_dec_arcsec
    );
    println!("Selected:   {}/{}", s.num_selected, s.num_obs);

    // The tagged solved covariance names each fitted parameter's slot.
    // Read σ_A2 from the A2 row rather than guessing at column order.
    let a2 = result.orbit.a2;
    let sc = result
        .solved_covariance
        .as_ref()
        .expect("the fit carries its solved covariance");
    let a2_row = sc.marsden_slots[1].expect("A2 was solved"); // (A1, A2, A3)
    let a2_sigma = sc.matrix[a2_row][a2_row].sqrt();
    println!("Fitted A2 (≈ Yarkovsky) = {a2:.3e} +/- {a2_sigma:.1e} au/d^2");
    // A2's value depends on the assumed fall-off with distance, the
    // semi-major-axis drift does not, so the drift is what compares across
    // solutions.
    let per_a2 = drift_per_a2(&ctx, &result.orbit)?;
    println!(
        "Semi-major-axis drift   = {:.1} +/- {:.1} m/yr",
        a2 * per_a2,
        a2_sigma * per_a2
    );
    println!("Reference               = -284.6 +/- 0.2 m/yr   (Farnocchia 2021, with");
    println!("                          OSIRIS-REx tracking)");

    // ── 3. Propagate the fitted orbit ~72 years (2011 → 2083) ───────
    // The orbit carries its fitted covariance and non-grav model, so the
    // 2060/2080 uncertainty story below is traceable to the astrometry.
    let orbit = result.orbit.clone().with_orbit_id("101955");
    let epochs: Vec<Epoch> = (0..5289)
        .map(|i| Epoch::from_mjd_tdb(55562.0 + 5.0 * i as f64))
        .collect();
    let prop_config = PropagationConfig {
        uncertainty_method: UncertaintyMethod::SecondOrder,
        events: EventConfig {
            close_approaches: true,
            ..Default::default()
        },
        ..Default::default()
    };

    let prop = ctx.propagate(std::slice::from_ref(&orbit), &epochs, &prop_config)?;

    // What the drift does to Bennu's position: the same fitted state with A2
    // set to zero, compared at two dates. The semi-major axis shrinks steadily,
    // so the along-track offset first grows with the square of the time; later
    // passes by the Earth then reshape it, and by 2060 it has changed sign.
    let mut no_drift = result.orbit.clone().with_nongrav(0.0, 0.0, 0.0);
    no_drift.covariance = None;
    let dates = [Epoch::from_mjd_tdb(64328.0), Epoch::from_mjd_tdb(73700.0)];
    let plain = PropagationConfig::default();
    let with_drift = ctx.propagate(std::slice::from_ref(&result.orbit), &dates, &plain)?;
    let without = ctx.propagate(std::slice::from_ref(&no_drift), &dates, &plain)?;
    println!("\nAlong-track offset from the drift (fit, minus the same state with A2 = 0):");
    for (i, date) in ["2035-01-01", "2060-08-29"].iter().enumerate() {
        let (f, n) = (&with_drift.states[i], &without.states[i]);
        let speed = f.velocity.iter().map(|v| v * v).sum::<f64>().sqrt();
        let along_au: f64 = (0..3)
            .map(|k| (f.position[k] - n.position[k]) * f.velocity[k] / speed)
            .sum();
        println!("  {date}  {:>+6.0} km", along_au * AU_M / 1000.0);
    }

    // ── 4. Close approaches ─────────────────────────────────────────
    println!("\nClose approaches (empyrean):");
    for ev in prop.events.iter().filter(|e| e.event_type == "periapsis") {
        let body = ev
            .body
            .map(|b| format!("{b:?}"))
            .unwrap_or_else(|| "n/a".into());
        println!(
            "  {:6}  MJD {:.3}  {:>12.0} km",
            body,
            ev.epoch.mjd(),
            ev.distance_km
        );
    }
    println!("Reference (JPL CAD nominal):");
    println!("  Earth   MJD 73725 (2060-09-23)   ~750,000 km");

    // ── 5. B-plane geometry at each Earth encounter ─────────────────
    // Gravitational covariance amplification at close approach made
    // quantitative: the 2060 3σ ellipse (now traceable to the
    // fitted covariance) inflates by orders of magnitude through the flyby.
    // The growth factor is computed live below.
    let b_planes = ctx.compute_b_planes(
        &[orbit],
        *epochs.last().unwrap(),
        &[UncertaintyMethod::SecondOrder],
        &[Origin::Earth],
    )?;
    println!("\nEarth B-plane geometry (empyrean):");
    let earth_sm: Vec<f64> = b_planes
        .iter()
        .filter(|b| b.body == Origin::Earth)
        .map(|bp| {
            println!(
                "  MJD {:.3}  |B| = {:>10.0} km  3-sigma semi-major = {:>8.1} km",
                bp.epoch.mjd(),
                bp.b_mag_km,
                bp.semi_major_3sig_km
            );
            bp.semi_major_3sig_km
        })
        .collect();
    if earth_sm.len() >= 2 {
        println!(
            "(2060 B-plane uncertainty input to any downstream resonant-return analysis; \
             3-sigma ellipse grows {:.0}x by 2080.)",
            earth_sm[1] / earth_sm[0]
        );
    }

    Ok(())
}

/// A block-diagonal refine prior: the fit's state 6x6 plus one diagonal prior
/// variance per parameter axis (zero cross terms). The Marsden / DT / AMRAT
/// prior rides the orbit's one packed joint now (present bit 0=A1, 1=A2, 2=A3,
/// 3=DT, 4=AMRAT). The removed `with_nongrav_covariance` /
/// `with_srp_amrat_variance` / `with_non_grav_dt_variance` builders are gone.
fn prior_joint(
    state6: [[f64; 6]; 6],
    param_vars: &[f64],
    present_bits: u32,
) -> empyrean::PackedJoint {
    let width = 6 + param_vars.len();
    let mut full = vec![vec![0.0_f64; width]; width];
    for (i, row) in state6.iter().enumerate() {
        full[i][..6].copy_from_slice(row);
    }
    for (k, &v) in param_vars.iter().enumerate() {
        full[6 + k][6 + k] = v;
    }
    let mut tri = Vec::with_capacity(width * (width + 1) / 2);
    for (i, row) in full.iter().enumerate() {
        tri.extend_from_slice(&row[..=i]);
    }
    empyrean::PackedJoint {
        layout: empyrean::AxisLayout {
            present: present_bits,
            considered: 0,
            marginalized: 0,
        },
        width: width as u8,
        tri,
        kind: empyrean::CovarianceKind::Linear,
        quality: empyrean::JointQuality::PositiveDefinite,
        functional: empyrean::JointFunctional::State,
        provenance: empyrean::JointProvenance::Derived,
        asserted_source: None,
        expansion_index: None,
    }
}
// empyrean:snippet:end
