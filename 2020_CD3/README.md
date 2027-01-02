# 2020 CD3: Earth's second known mini-moon

[![Python](https://img.shields.io/badge/Python-main.py-3776AB?logo=python&logoColor=white&style=flat-square)](./main.py)
[![Rust](https://img.shields.io/badge/Rust-main.rs-B7410E?logo=rust&logoColor=white&style=flat-square)](./main.rs)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Empyrean-Dynamics/empyrean-scenarios/blob/main/2020_CD3/main.ipynb)

Prefer a notebook? [main.ipynb](./main.ipynb) is the same walkthrough,
rendered on GitHub with executed outputs, or open it in Colab with the
badge above.

## The story

2020 CD3 is a 1–1.5 m natural object discovered by Catalina Sky
Survey on 2020-02-15. Backwards-propagation showed it had been
gravitationally captured by the Earth-Moon system since around 2017, making it Earth's second known temporarily-captured mini-moon
after 2006 RH120 (Fedorets et al. 2020). It escaped the Earth-Moon
system in March 2020.

The CD3 event tests a propagator's ability to handle:

- **Non-Keplerian gravitational capture**: the orbit's loosely-bound
  loops through the Earth-Moon system during the capture episode are
  chaotic and non-Keplerian throughout.
- **Dense close-approach detection**: over the ~3-year capture, the
  object made hundreds of close passes by both Earth and the Moon.
- **Inverse-square non-gravitational acceleration**: for a small
  object, solar-radiation pressure is non-trivial and the propagator
  must include it explicitly.

## What the script does

1. **Queries JPL SBDB for 2020 CD3.** The orbit ships an
   inverse-square non-grav coefficient (radiation-pressure analogue of
   the cometary A1 model) which the propagator picks up automatically.

2. **Propagates 2001 → 2020 at 1-day cadence (~19 years).** Window
   covers the long pre-capture cruise, the full capture episode, and
   the approach to escape. Dense-output triggers refine the trajectory automatically
   during each capture pass.

3. **Counts capture events + close approaches.** The headline numbers
   are the `CaptureStart` / `CaptureEnd` events (the transitions in
   and out of gravitational capture) and the Moon close-approach
   periapses
   along the way (12 with the SBDB non-grav coefficients, 4 for the
   gravity-only control). In-capture *geocentric* passes are
   orbital structure around the current central body, not close
   approaches (the engine emits no CA events for them), so the
   geocentric minimum is read off the propagated states instead.

## Reference values

| Quantity | Reference value | Source |
|---|---|---|
| Discovery | 2020-02-15, Catalina Sky Survey | MPC |
| Estimated diameter | 1–1.5 m | Fedorets et al. 2020 |
| Capture window | ~2017 → 2020-03 (~3 years) | Fedorets et al. 2020 |
| Mini-moon classification | Temporarily-Captured Object (TCO) | Granvik et al. 2012 |

## Expected output (rough)

```
Object: (2020 CD3)
Epoch MJD TDB: 58914.0
non-grav coefficients (SBDB):  A1 = 1.357e-10  A2 = 0.000e+00  A3 = 0.000e+00 au/d^2

── With SBDB non-grav (A1 = 1.357e-10) ──
Capture starts: 1
Capture ends:   1
Capture window: MJD 56493.359 → MJD 58976.229  (2482.9 days, 6.80 years)
Close-approach periapses: Earth 0, Moon 12  (in-capture geocentric passes are orbital structure around the central body, not close approaches, so no events are emitted)
Closest geocentric distance (daily-sampled states): MJD 58248.000       31026 km

── Gravity-only control (A1 = A2 = A3 = 0) ──
Capture starts: 2
Capture ends:   2
Capture window: MJD 57951.458 → MJD 58010.493  (59.0 days, 0.16 years)
Close-approach periapses: Earth 0, Moon 4  (in-capture geocentric passes are orbital structure around the central body, not close approaches, so no events are emitted)
Closest geocentric distance (daily-sampled states): MJD 58893.000       86846 km

Reference: capture period ~2017-2020 (Fedorets+ 2020).
```

## What the capture start does and does not say

The end of the capture (MJD 58976, 2020-05-07 by the energy test) comes 62
days after the solution's epoch and is well determined. The start is not. The
script's capture begins at MJD 56493 (2013-07-20), about four years before the
~2017 of Fedorets et al. 2020, and before JPL's own trajectory (Horizons,
solution 27), which becomes bound between 2017-09-04 and 2017-12-13.

The difference comes from Earth's gravity field. JPL integrates this object
with a degree and order 4 field within 0.1 au of Earth; the engine's standard
force model carries the zonal terms J2 to J4 only. Flown backward from the same
state, the two agree to better than a meter until the pass of 2020-02-14 at
87,000 km from Earth, which separates them by 0.3 km, and every earlier pass
multiplies the difference:

| Date | Distance from JPL's trajectory |
|---|---|
| 2020-02-16, before the first close pass (backward) | 0.0004 km |
| 2020-02-11, after it | 0.33 km |
| 2019-08-05 | 129 km |
| 2019-01-17 | 5,000 km |
| 2018-03-23 | 13,500 km |
| 2017-09-04 | 575,000 km |

Read the events as a demonstration of the capture detector on a chaotic orbit.
The counts of events and Moon periapses before 2019 depend on the force model
and on the live SBDB solution, and are not a history of the object.

## See also

- [Fedorets et al. 2020, "Establishing Earth's minimoon population through characterization of asteroid 2020 CD3"](https://ui.adsabs.harvard.edu/abs/2020AJ....160..277F/abstract)
- [Granvik et al. 2012, "The population of natural Earth satellites"](https://ui.adsabs.harvard.edu/abs/2012Icar..218..262G/abstract)
- explore-mode scenario: <https://empyrean-dynamics.com/explore/2020cd3>
