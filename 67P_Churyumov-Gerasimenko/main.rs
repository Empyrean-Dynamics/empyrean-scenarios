//! 67P/Churyumov-Gerasimenko: fitting the outgassing time delay DT.
//!
//! Rust twin of `67P_Churyumov-Gerasimenko/main.py`. Reproduces the 67p explore-mode
//! scenario from <https://empyrean-dynamics.com/explore/67p>.
//!
//! Run:
//! ```bash
//! cargo run --release --bin comet67p
//! ```

// empyrean:snippet:start
use empyrean::{
    AxisLayout, Context, ODConfig, Observation, Observations, PackedJoint, ParamDisposition,
    Representation, SolveFor, SolveForParams, query_observations, query_sbdb,
};

// The arc of JPL's solution K284/1 (2026-09-04), as UTC times: 2008-06-01 to
// 2025-06-21, 8,610 observations used.
const FIRST_NIGHT: &str = "2008-06-01";
const LAST_NIGHT: &str = "2025-06-21T23:59";
// JPL's 1 sigma on the four parameters (SBDB): au/d^2 for A1, A2, A3; days for DT.
const JPL_SIGMA: [f64; 4] = [1.321e-11, 2.921e-12, 1.147e-11, 1.18];
// Priors, 1 sigma, wide on every axis: 1e-4 au and 1e-6 au/d on the state, 1e-9
// au/d^2 on A1, A2 and A3 (the size of A1 itself) and 20 d on DT. JPL's own
// covariance is not used as the prior: it already holds these observations, and
// the fit would count them twice.
const SIGMAS: [f64; 10] = [1e-4, 1e-4, 1e-4, 1e-6, 1e-6, 1e-6, 1e-9, 1e-9, 1e-9, 20.0];
const NAMES: [&str; 3] = ["A1", "A2", "A3"];

/// Scientific notation with the exponent padded to two digits, as Python prints.
fn sci(x: f64, digits: usize) -> String {
    let s = format!("{x:.digits$e}");
    let (mantissa, exponent) = s.split_once('e').expect("scientific notation");
    let exponent: i32 = exponent.parse().expect("exponent");
    format!(
        "{mantissa}e{}{:02}",
        if exponent < 0 { '-' } else { '+' },
        exponent.abs()
    )
}

fn main() -> empyrean::Result<()> {
    let ctx = Context::from_data_dir(None)?;

    // -- 1. JPL's solution: the seed and the reference ------------------
    // SBDB ships the Marsden A1, A2, A3, the water-ice g(r) constants and the
    // outgassing delay DT, all on the orbit.
    let sbdb = query_sbdb(&["67P"], None)?
        .orbits
        .into_iter()
        .next()
        .expect("SBDB returned no orbit for 67P");
    let jpl_dt = sbdb.non_grav_dt.expect("SBDB ships DT for 67P");
    let jpl = [sbdb.a1, sbdb.a2, sbdb.a3, jpl_dt];
    println!("JPL SBDB solution (the seed and the reference):");
    for (k, name) in NAMES.iter().enumerate() {
        println!(
            "  {name} = {} +/- {} au/d^2",
            sci(jpl[k], 3),
            sci(JPL_SIGMA[k], 1)
        );
    }
    println!("  DT = {:.2} +/- {:.2} d", jpl[3], JPL_SIGMA[3]);

    // -- 2. Prime the orbit with the priors ----------------------------
    // DT is fitted by refine, from an orbit that declares a prior on it. The
    // solve is Cartesian, so move the seed out of SBDB's cometary elements.
    let cart = ctx
        .transform_orbits(
            std::slice::from_ref(&sbdb),
            Representation::Cartesian,
            sbdb.state.frame,
            sbdb.state.origin,
        )?
        .orbits;
    let var = |i: usize, j: usize| if i == j { SIGMAS[i] * SIGMAS[i] } else { 0.0 };
    let prior = PackedJoint {
        layout: AxisLayout {
            present: 0b1111, // the A1, A2, A3 and DT axes
            considered: 0,
            marginalized: 0,
        },
        width: 10,
        tri: (0..10)
            .flat_map(|i| (0..=i).map(move |j| var(i, j)))
            .collect(),
        kind: empyrean::CovarianceKind::Linear,
        quality: empyrean::JointQuality::PositiveDefinite,
        functional: empyrean::JointFunctional::State,
        provenance: empyrean::JointProvenance::Derived,
        asserted_source: None,
        expansion_index: None,
    };
    let mut primed = cart.orbits[0].clone().with_covariance(prior);
    primed.state.covariance = Some(std::array::from_fn(|i| std::array::from_fn(|j| var(i, j))));

    // -- 3. Fit the state, A1, A2, A3 and DT over JPL's arc -------------
    let all = query_observations(&["67P"], None)?;
    let kept: Vec<Observation> = all
        .iter()
        .filter(|o| FIRST_NIGHT <= o.obs_time.as_str() && o.obs_time.as_str() <= LAST_NIGHT)
        .collect();
    let first = kept.iter().map(|o| o.obs_time.as_str()).min();
    let last = kept.iter().map(|o| o.obs_time.as_str()).max();
    println!(
        "\n{} optical observations, {} to {}",
        kept.len(),
        &first.expect("observations")[..10],
        &last.expect("observations")[..10]
    );
    let result = ctx.refine(
        &primed,
        &Observations::from_array(&kept)?,
        &ODConfig {
            solve_for: SolveForParams::Explicit(SolveFor {
                marsden: [ParamDisposition::Solved; 3],
                dt: ParamDisposition::Solved,
                ..Default::default()
            }),
            ..Default::default()
        },
    )?;
    let s = &result.summary;
    println!(
        "Converged:  {}",
        if result.converged { "True" } else { "False" }
    );
    println!("chi2/dof:   {:.3}", s.reduced_chi2);
    println!(
        "RMS:        RA.cos(d) {:.3}\"  Dec {:.3}\"",
        s.rms_ra_arcsec, s.rms_dec_arcsec
    );
    println!("Selected:   {}/{}", s.num_selected, s.num_obs);

    // -- 4. Fitted parameters with 1 sigma, against JPL ------------------
    let sc = result
        .solved_covariance
        .as_ref()
        .expect("the fit carries a solved covariance");
    let [Some(s1), Some(s2), Some(s3)] = sc.marsden_slots else {
        panic!("expected A1, A2 and A3 solved");
    };
    let slots = [s1, s2, s3, sc.dt_slot.expect("DT solved")];
    let orbit = &result.orbit;
    let fitted_dt = orbit.non_grav_dt.expect("the fit carries DT");
    let fit = [orbit.a1, orbit.a2, orbit.a3, fitted_dt];
    let sigma = slots.map(|k| sc.matrix[k][k].sqrt());
    let gap = |k: usize| (fit[k] - jpl[k]) / sigma[k].hypot(JPL_SIGMA[k]);
    println!("\nFitted, with 1 sigma and the difference from JPL in combined sigma:");
    for (k, name) in NAMES.iter().enumerate() {
        println!(
            "  {name} = {} +/- {} au/d^2   {:+.2}",
            sci(fit[k], 3),
            sci(sigma[k], 1),
            gap(k)
        );
    }
    println!(
        "  DT = {:.2} +/- {:.2} d   {:+.2}",
        fit[3],
        sigma[3],
        gap(3)
    );

    Ok(())
}
// empyrean:snippet:end
