# 67P/Churyumov-Gerasimenko: cometary non-grav vs gravity-only control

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

## What the script does

1. **Queries JPL SBDB for 67P.** The SBDB solution ships the
   Marsden water-sublimation A1/A2/A3 coefficients. The propagator
   picks them up automatically and integrates the non-grav alongside
   the gravitational forces.

2. **Propagates 2012 → 2028 at 10-day cadence.** Window covers the
   Rosetta-era 2015 perihelion, the 2021 perihelion, and the
   upcoming 2028 perihelion.

3. **Re-builds the same orbit *without* the non-grav coefficients
   and propagates a control run.** This is the gravity-only twin:
   identical state at the SBDB epoch, identical force model except
   for outgassing.

4. **Differences the two trajectories.** The L2 separation between
   the non-grav and gravity-only states grows secularly, accumulating
   into a ~180,000 km along-track displacement over the 16-year
   propagation window. That accumulated separation is the
   integrated effect of outgassing: the quantity every cometary
   ephemeris pipeline has to model in order to recover the orbit.

## Reference values

| Quantity | Reference value | Source |
|---|---|---|
| Orbital period | 6.44 years (elements of 2015) | JPL SBDB, K284/1 |
| Perihelion distance | 1.24 au in 2015, 1.21 au in 2021 and 2028 | JPL Horizons, K284/1 |
| Last perihelion | 2021-11-02 | JPL Horizons, K284/1 |
| Next perihelion | 2028-04-09 | JPL Horizons, K284/1 |
| Marsden A1 | ~1×10⁻⁹ au/d² (radial) | JPL SBDB |
| Apophis A2 magnitude (for comparison) | ~3×10⁻¹⁴ au/d² | JPL SBDB |

## Expected output (rough)

```
non-grav coefficients (SBDB):
  A1 = 1.043e-09 au/d^2
  A2 = -6.734e-11 au/d^2
  A3 = 2.960e-10 au/d^2
  DT = 45.69 d  (SBDB reference outgassing lag)

11207 optical observations
Converged:  True
chi2/dof:   1.342
RMS:        RA.cos(d) 1.173"  Dec 1.108"

Fitted DT = 37.41 +/- 0.34 d
SBDB DT   = 45.69 d
(The fit measures the outgassing lag directly from the astrometry, with an honest sigma from the solved covariance.)
```

The exact separation depends on the SBDB epoch and the latest
non-grav fit, which is updated as new astrometry arrives. The
qualitative result (some 180,000 km of cumulative displacement) is
robust across plausible solutions.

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

The script's "magnitude of A1 ≈ 36,000× |Apophis A2|" line is purely a
*magnitudes-comparison* statement: it's not saying the physics is
similar, only that the absolute scale of the acceleration on 67P is
much larger than the Yarkovsky drift on a typical near-Earth asteroid.

## See also

- [Marsden et al. 1973, "Comets and nongravitational forces. V"](https://ui.adsabs.harvard.edu/abs/1973AJ.....78..211M/abstract)
- ESA Rosetta mission: <https://www.esa.int/Science_Exploration/Space_Science/Rosetta>
- explore-mode scenario: <https://empyrean-dynamics.com/explore/67p>
