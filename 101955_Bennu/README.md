# Bennu: measuring Yarkovsky drift from optical + radar astrometry + the 2060 Earth encounter

[![Python](https://img.shields.io/badge/Python-main.py-3776AB?logo=python&logoColor=white&style=flat-square)](./main.py)
[![Rust](https://img.shields.io/badge/Rust-main.rs-B7410E?logo=rust&logoColor=white&style=flat-square)](./main.rs)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Empyrean-Dynamics/empyrean-scenarios/blob/main/101955_Bennu/main.ipynb)

Notebook twin: [`main.ipynb`](./main.ipynb), rendered on GitHub with
executed outputs, or open it in Colab with the badge above.

## The story

101955 Bennu is a ~490 m near-Earth asteroid and the target of NASA's
OSIRIS-REx sample-return mission, which deposited its sample capsule
in Utah on 2023-09-24. Bennu is the textbook case of an orbit that drifts for a
non-gravitational reason: sunlight absorbed and re-radiated off-centre (the
Yarkovsky effect) pushes along the track and shrinks the semi-major axis by
284.6 ± 0.2 m per year (Farnocchia et al. 2021, from ground-based astrometry
and OSIRIS-REx tracking). Radar made that measurable from the ground: with the
1999, 2005 and 2011 ranging, Chesley et al. (2014) found 284 ± 1.5 m per year
before the spacecraft arrived.

This scenario measures the drift from the same kind of data instead of quoting
it. empyrean fits the transverse Marsden coefficient A2 under an inverse-square
law, which captures the leading 1/r² scaling of the effect (Farnocchia et al.
2013). The number A2 depends on the law assumed (Chesley et al. publish
-4.618×10⁻¹⁴ au/d² for an r^-2.25 law); the drift in metres per year does not, so
that is what the script compares.

The 2060 Earth encounter is the geometric event that any future-impact
analysis is anchored on. Bennu passes ~750,000 km geocentric (about
1.95 lunar distances), and the encounter B-plane geometry is the input
that downstream resonant-return analyses (Valsecchi-Rossi-Milani 2003
keyhole catalog; deferred capability) consume. Farnocchia 2021 showed
that with the A2 measured, every Bennu impact through the year 2300 is
constrained to better than 1-in-1750 cumulative probability.

## What the script does

1. **Pulls the astrometry: MPC optical + JPL radar.** ~600 optical
   observations spanning 1999–2025, plus the 29 Arecibo/Goldstone
   delay/Doppler measurements from the 1999, 2005, and 2011
   apparitions. Radar ranging pins the line-of-sight distance at about
   150 m.

2. **Measures the drift in one fit.** A state-only fit of the 1999-2000
   discovery apparition supplies the starting orbit. Then a single fit of the
   state and A2 takes all 603 optical and 29 radar observations. Its priors are
   wide and independent of the data (1e-4 au and 1e-6 au/d on the state, 1e-12
   au/d² on A2, about 20 times the signal); the starting fit's own covariance is
   not reused, because it already holds the 1999-2000 observations and would
   count them twice. A1 and A3 are held at zero.

3. **Shows what the drift does to the position**, by propagating the same
   fitted state with and without A2. By 2035 Bennu is 445 km ahead of where it
   would be without the drift, close to the steady growth with the square of
   the time that a shrinking orbit gives. Later passes by the Earth reshape the
   offset, and just before the 2060 encounter it is 1,421 km the other way.

4. **Propagates ~72 years (2011 → 2083) at 5-day cadence**, smooth at
   planet-radius zoom where a 30-day cadence shows piecewise-linear segments.
   The span covers the 2060 Earth encounter and the 2080 follow-up.

5. **Reads close approaches + per-encounter B-plane geometry.** The
   3σ semi-major of the projected uncertainty ellipse at the 2060
   encounter is traceable end-to-end to the fit in step 2: the
   ellipse is exactly what this scenario's own astrometry supports,
   not a quoted catalog covariance.

## Reference values

| Quantity | Reference value | Source |
|---|---|---|
| Diameter | ~490 m | OSIRIS-REx in-situ |
| Semi-major-axis drift | −284.6 ± 0.2 m / year | Farnocchia et al. 2021 (with OSIRIS-REx tracking) |
| Semi-major-axis drift | −284 ± 1.5 m / year | Chesley et al. 2014 (optical and radar to 2013) |
| 2060 Earth CA epoch | 2060-09-23 (MJD ~73725) | JPL CAD |
| 2060 Earth CA distance | 749,162 km (1.95 LD) | JPL CAD |
| 2080 Earth CA distance | 2,338,281 km (2080-09-22) | JPL CAD |
| Cumulative IP through 2300 | ≤ 1 in 1,750 | Farnocchia et al. 2021 |

## Expected output (rough)

```
603 optical + 29 radar (delay/Doppler)
Anchor (1999-2000, 217 optical + 10 radar): chi2/dof 0.33
Converged:  True
chi2/dof:   0.201
RMS:        RA·cos(d) 0.669"  Dec 0.342"
Selected:   627/632
Fitted A2 (≈ Yarkovsky) = -4.465e-14 +/- 2.4e-16 au/d^2
Semi-major-axis drift   = -278.9 +/- 1.5 m/yr
Reference               = -284.6 +/- 0.2 m/yr   (Farnocchia 2021, with
                          OSIRIS-REx tracking)

Along-track offset from the drift (fit, minus the same state with A2 = 0):
  2035-01-01    +445 km
  2060-08-29   -1421 km

Close approaches (empyrean):
  Earth   MJD 73725.025        749205 km
  Earth   MJD 81029.030       2317330 km
Reference (JPL CAD nominal):
  Earth   MJD 73725 (2060-09-23)   ~750,000 km

Earth B-plane geometry (empyrean):
  MJD 73725.025  |B| =     759839 km  3-sigma semi-major =     34.7 km
  MJD 81029.030  |B| =    2327158 km  3-sigma semi-major =  15256.2 km
(2060 B-plane uncertainty input to any downstream resonant-return analysis; 3-sigma ellipse grows 439x by 2080.)
```

## The measurement, in context

The fit gives A2 = -4.465×10⁻¹⁴ ± 2.4×10⁻¹⁶ au/d², a semi-major axis that
shrinks by 278.9 ± 1.5 m per year. That is 2.0% less than the value with
spacecraft tracking, and **3.8 of our sigma away**: the stated uncertainty does
not cover the gap. Most of it has a known cause. empyrean, like JPL's Horizons
for small bodies, includes the relativistic effect of the Sun only. Bennu passed
close to the Earth in 1999 and 2005, and Chesley et al. (2014, Table 5) show
that leaving out the Earth's own relativistic term weakens the fitted drift by
4.4 m per year. The sigma describes the noise in the observations, not the
forces left out of the model.

Radar carries this measurement. The 2011 ranging comes 12 years after the first,
and a drift of a few hundred metres per year in the semi-major axis has by then
moved Bennu along its orbit by more than a hundred kilometres, against delays
measured to about 150 metres.

The same gap shows at the encounters. The 2060 miss distance, 749,205 km, is
43 km from JPL's 749,162 km, a little more than the 3σ semi-major axis of our
encounter ellipse (35 km). By the 2080 follow-up that ellipse is 15,256 km, about
440 times larger, because the 2060 pass stretches it, and our miss distance of
2,317,330 km is 20,951 km from JPL's 2,338,281 km. Where Bennu threads the 2060
B-plane controls almost everything about its 22nd-century trajectory.

|B| is the impact parameter, the distance the incoming asymptote would miss
by without Earth's gravity, so it is larger than the closest approach
(759,839 km against 749,205 km in 2060).

## See also

- [Chesley et al. 2014, "Orbit and bulk density of the OSIRIS-REx target asteroid (101955) Bennu"](https://ui.adsabs.harvard.edu/abs/2014Icar..235....5C/abstract): the radar-anchored Yarkovsky detection this scenario retraces
- [Farnocchia et al. 2021, "Ephemeris and hazard assessment for near-Earth asteroid (101955) Bennu based on OSIRIS-REx data"](https://ui.adsabs.harvard.edu/abs/2021Icar..36914594F/abstract)
- OSIRIS-REx mission: <https://www.nasa.gov/osiris-rex>
- explore-mode scenario: <https://empyrean-dynamics.com/explore/bennu>
