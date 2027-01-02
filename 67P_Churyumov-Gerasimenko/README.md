# 67P/Churyumov-Gerasimenko: fitting the outgassing time delay DT

[![Python](https://img.shields.io/badge/Python-main.py-3776AB?logo=python&logoColor=white&style=flat-square)](./main.py)
[![Rust](https://img.shields.io/badge/Rust-main.rs-B7410E?logo=rust&logoColor=white&style=flat-square)](./main.rs)
[![Jupyter](https://img.shields.io/badge/Jupyter-main.ipynb-F37626?logo=jupyter&logoColor=white&style=flat-square)](./main.ipynb)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Empyrean-Dynamics/empyrean-scenarios/blob/main/67P_Churyumov-Gerasimenko/main.ipynb)

The notebook twin, [`main.ipynb`](./main.ipynb), is rendered on GitHub
with executed outputs, or open it in Colab with the badge above.

## The story

67P/Churyumov-Gerasimenko is the target of ESA's Rosetta mission.
The spacecraft rendezvoused with the comet in August 2014, set the Philae
lander down on its surface that November, and accompanied it through the
2015 perihelion. 67P is a Jupiter-family comet with a 6.4-year orbital
period and a perihelion distance of ~1.2 au, deep enough into the
inner solar system that water-ice sublimation drives a measurable
non-gravitational acceleration on the nucleus.

The Marsden A1/A2/A3 model parameterises that outgassing as a
water-sublimation g(r) function modulating three orthogonal
acceleration components (radial, transverse, normal). For 67P, A1 is
~1×10⁻⁹ au/d², about 36,000 times the magnitude of Apophis's
A2 (transverse, ≈ Yarkovsky thermal recoil), although the physics is
completely different (outgassing recoil vs anisotropic thermal
re-radiation). What the two share is that both manifest as cumulative
along-track displacement that grows secularly over many orbits, and
both fit into the same Marsden A1/A2/A3 parameterization with
different g(r) shapes (water-ice for comets, inverse-square for
Yarkovsky-on-asteroids).

The outgassing does not peak at perihelion. Thermal inertia carries the
activity past the sub-solar maximum, and JPL's solution models that with a
fourth parameter, the time delay DT: g(r) is evaluated at the distance the
comet had DT days earlier. For 67P the delay is about a month and a half.

## What the script does

1. **Queries JPL SBDB for 67P.** The solution ships the Marsden A1, A2 and A3,
   the water-ice g(r) constants and DT. It is the seed of the fit and the
   reference it is compared with.

2. **Primes the orbit with wide, independent priors**: 1e-4 au and 1e-6 au/d on
   the state, 1e-9 au/d² on each of A1, A2 and A3 (the size of A1 itself) and
   20 days on DT. JPL's own covariance is not used as the prior, because it
   already holds these observations and the fit would count them twice.

3. **Fits all ten parameters over the arc of JPL's solution** (K284/1,
   2008-06-01 to 2025-06-21), from the optical astrometry the Minor Planet
   Center holds for it: 9,800 observations, of which the fit uses 9,564. JPL's
   solution uses 8,610.

4. **Compares the four outgassing parameters with JPL's.** DT = 48.96 ± 1.33 d
   against 45.67 ± 1.18 d. The differences are −1.82 (A1), −1.51 (A2),
   −1.99 (A3) and +1.86 (DT) combined sigma. The combined sigma treats the two
   fits as independent, and they share most of their observations, so read
   these as sizes and not as probabilities. The two fits weight and select the
   observations differently.

## Reference values

| Quantity | Reference value | Source |
|---|---|---|
| Orbital period | 6.44 years (elements of 2015) | JPL SBDB, K284/1 |
| Perihelion distance | 1.24 au in 2015, 1.21 au in 2021 and 2028 | JPL Horizons, K284/1 |
| Last perihelion | 2021-11-02 | JPL Horizons, K284/1 |
| Next perihelion | 2028-04-09 | JPL Horizons, K284/1 |
| A1 (radial) | (1.043 ± 0.013)×10⁻⁹ au/d² | JPL SBDB, K284/1 |
| A2 (transverse) | (−6.73 ± 0.29)×10⁻¹¹ au/d² | JPL SBDB, K284/1 |
| A3 (normal) | (2.96 ± 0.11)×10⁻¹⁰ au/d² | JPL SBDB, K284/1 |
| DT | 45.67 ± 1.18 d | JPL SBDB, K284/1 |
| Apophis A2 magnitude (for comparison) | ~3×10⁻¹⁴ au/d² | JPL SBDB |

## Expected output (rough)

```
JPL SBDB solution (the seed and the reference):
  A1 = 1.043e-09 +/- 1.3e-11 au/d^2
  A2 = -6.734e-11 +/- 2.9e-12 au/d^2
  A3 = 2.960e-10 +/- 1.1e-11 au/d^2
  DT = 45.67 +/- 1.18 d

9800 optical observations, 2008-06-01 to 2025-06-21
Converged:  True
chi2/dof:   0.301
RMS:        RA.cos(d) 0.584"  Dec 0.570"
Selected:   9564/9800

Fitted, with 1 sigma and the difference from JPL in combined sigma:
  A1 = 1.008e-09 +/- 1.4e-11 au/d^2   -1.82
  A2 = -7.382e-11 +/- 3.2e-12 au/d^2   -1.51
  A3 = 2.598e-10 +/- 1.4e-11 au/d^2   -1.99
  DT = 48.96 +/- 1.33 d   +1.86
```

The numbers move a little as JPL updates its solution and the Minor Planet
Center adds or revises observations inside the arc.

## A note on Marsden vs Yarkovsky

The two non-gravitational accelerations are sometimes lumped together
because both manifest as "small acceleration that drifts the orbit
secularly." They are physically distinct:

- **Marsden water-sublimation** (cometary): outgassing of volatile
  ices on the dayside applies a thrust opposite to the local sub-solar
  surface normal. Modelled as `g(r) = α (r/r₀)^(-m) (1 + (r/r₀)^n)^(-k)`
  modulating (A1, A2, A3) Cartesian-projected components. Drops off
  rapidly outside ~3 au as the ice stops sublimating.

- **Yarkovsky** (asteroidal): anisotropic thermal re-radiation from a
  rotating body produces a tangential acceleration whose sign depends
  on the body's spin direction (prograde rotators drift outward,
  retrograde drift inward). The leading distance dependence scales as
  1/r² (solar flux); higher-order corrections come from spin axis
  obliquity, thermal inertia, and YORP. Here, empyrean fits the leading
  term as the Marsden A2 coefficient with inverse-square g(r); a real
  first-principles Vokrouhlický thermal model (computing A2 from spin
  and thermal inertia) is on the engine roadmap.

A1 on 67P is about 36,000 times Apophis's A2. That compares magnitudes only;
the physics is different.

## See also

- [Marsden et al. 1973, "Comets and nongravitational forces. V"](https://ui.adsabs.harvard.edu/abs/1973AJ.....78..211M/abstract)
- ESA Rosetta mission: <https://www.esa.int/Science_Exploration/Space_Science/Rosetta>
- explore-mode scenario: <https://empyrean-dynamics.com/explore/67p>
