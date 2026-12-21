---
title: Dynamics and time
description: Coordinates, force models, numerical propagation and time scales.
---

Trajecta propagates an orbit by integrating its equations of motion with the
selected force model. The same dynamics is used by orbit fitting, ephemerides
and risk calculations, subject to the options of the particular calculation.

## State and reference frame

The orbital state consists of heliocentric position **r** and velocity **v**
in the J2000 ecliptic frame. Core propagation uses AU for position, AU/day for
velocity and AU/day² for acceleration. Results shown or exported by a feature
may use other units or an equatorial frame; check the accompanying labels.

With an available DE440 or DE441 source, `BarycentricIntegrator` translates the initial
heliocentric state to the Solar System barycentre, integrates it there and
translates the resulting state back. The Sun's barycentric position, velocity
and acceleration come from the planetary ephemeris. This change of origin does
not change the reference-plane orientation.

## Equations of motion

The propagated state follows `dr/dt = v` and `dv/dt = a`. In the heliocentric
force evaluation, the acceleration combines:

| Contribution | Description |
| --- | --- |
| Sun | Central Newtonian solar gravity. |
| Planets, Moon and Pluto | Direct point-mass accelerations for the enabled bodies. Earth and Moon are separate perturbers. |
| Solar System origin | Correction for the barycentric acceleration of the Sun supplied by the selected planetary ephemeris. |
| Massive asteroids | Optional direct perturbations from the SB441-N16 kernel. |
| Relativity | Configurable Einstein–Infeld–Hoffmann (EIH) correction. |
| Solar oblateness | Solar J2, with a fixed tilted pole in the J2000 frame. |
| Planetary zonal harmonics | Corrections for the non-spherical gravity of Earth, Mars, Jupiter, Saturn, Uranus and Neptune at distances below 0.1 AU. |
| Non-gravitational | An optional acceleration defined by the selected model and parameters. |

The selected DE440 or DE441 ephemeris supplies body states and point-mass gravitational parameters. If the selected
calculation enables massive asteroids, SB441-N16 must also be available. Its
asteroid point-mass terms are separate from the EIH correction. A body's
selection in **Forces** controls its direct contribution; the Sun's
origin acceleration from the planetary ephemeris is still used for the heliocentric transformation.
For a connected planetary ephemeris, or for SB441-N16 when enabled, propagation reports
an error if a required state is unavailable at an evaluation epoch. It does not
extrapolate the kernel or silently omit an enabled asteroid.

Full EIH includes the Sun and enabled planetary bodies in the outer sum; the
Sun-only option retains planetary terms in the inner sums. EIH can also be
disabled.

For an object identified as one of the perturbers, the corresponding direct
self-perturbation can be excluded through its target identifier. Compare force
settings and kernels when comparing trajectories produced by different tools.

## Zonal harmonics

At each force evaluation, Trajecta applies a planet's zonal terms only if
the planet is enabled in **Forces** and the distance to the centre listed
below is **less than 0.1 AU**. The cutoff applies to the zonal correction,
not to the planet's point-mass gravity.

| Planet | Nonzero terms | Centre used for the correction | Settings |
| --- | --- | --- | --- |
| Earth | J2, J3, J4 | Earth's centre | Each term can be switched on or off. |
| Mars, Jupiter | J2, J3, J4 | Planetary system barycentre | Automatic |
| Saturn, Uranus, Neptune | J2, J4 | Planetary system barycentre | Automatic; J3 is set to zero. |

For Earth, the gravity axis can follow the modelled pole at the calculation
epoch or remain fixed at the J2000 pole. This choice does not affect
observatory positions or other coordinate transformations.

For the other five planets, Trajecta uses the system barycentre from
[DE440 or DE441](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440_and_de441.pdf)
as an approximation to the planet's centre. The model uses a fixed set of
gravity coefficients and a reference radius for each planet. It does not
model the individual gravitational pulls of those planets' moons.

Solar J2 uses the same DE440 coefficient and reference radius with either
planetary ephemeris. The planetary distance cutoff does not apply to the Sun.

## Non-gravitational acceleration

The model resolves acceleration into radial, transverse and orbit-normal
directions. With unit vectors **R**, **T** and **N**, it has the form:

```text
a_ng = g(r) · (A1 R + A2 T + A3 N)
```

`A1`, `A2` and `A3` are acceleration coefficients in AU/day². The radial
direction points away from the Sun, the normal follows `r × v`, and the
transverse direction completes the orbital frame.

| Model | Distance law and parameters |
| --- | --- |
| Inverse square | `g(r) = 1 / r²`, with `r` in AU; supports A1, A2, A3 and an optional time shift DT. A1 can be fitted on its own. |
| Yarkovsky | The same inverse-square law with a transverse A2 term. |
| Marsden H2O | Water-sublimation law with A1, A2, A3 and an optional time shift DT. |
| Marsden CO | Carbon-monoxide law with A1, A2, A3 and an optional time shift DT. |

The Marsden laws use `g(r) = α (r/r0)^(-m) [1 + (r/r0)^n]^(-k)`.
For a nonzero DT in a supported model, the implementation evaluates the
distance for `g` at a shifted point on the instantaneous two-body orbit. The
acceleration directions are evaluated from the current state. Which coefficients
are estimated is part of the fit configuration; a fitted coefficient is not
automatically a direct measurement of a single physical mechanism.

## Numerical integration

OrbitalCore provides the fifteenth-order Gauss–Radau integrators **RA15** and
**IAS15**. The application fit settings expose RA15 and an initial step; the
integrator adapts its subsequent steps. Encounter monitoring can further
restrict steps near a target body. An initial step is not a fixed output interval.

The current core constants are `RA15Integrator::kAccuracy = 1e-12` and
`IAS15Integrator::kEpsilon = 1e-9`. They control different step-selection
schemes and are not interchangeable error tolerances. IAS15's adaptive minimum
is 0.001 day; an encounter cap or a shortened final step can be smaller.
State and elapsed-time accumulation use compensated arithmetic.

When a calculation requests derivatives, the integrator advances the state,
state transition matrix and non-gravitational sensitivities together. Step
control uses the physical state rather than the size of the derivative blocks.
Dense output can evaluate a state between accepted integration steps without
making the output spacing the integration step size.

## State transition and covariance

The state transition matrix **Φ** describes how a change in the initial state
affects the propagated state. With `x = (r, v)` and `f = (v, a)`, the
variational equations are:

```text
dΦ/dt = (∂f/∂x) Φ,    Φ(t0) = I
```

The force pipeline supplies position and velocity derivatives of its
acceleration. When non-gravitational coefficients are fitted, their
sensitivities are propagated as additional columns. A covariance can then be
transported through the corresponding linearized state and parameter mapping.
The matrix is a local description around the nominal trajectory; a strongly
nonlinear uncertainty region may require sampling instead.

## Time scales

The core uses **TDB** for dynamical epochs, propagation and ephemeris queries.
MJD is a numerical representation of an epoch, not a time scale: an MJD must
still be identified as TDB, TT, UTC or UT1. Internal propagation paths use MJD
TDB; API or export formats may also express epochs as Julian dates.

| Scale | Role |
| --- | --- |
| UTC | Civil observation and interface times, including leap seconds. |
| TT | Terrestrial uniform time used in time and Earth-orientation transformations. |
| TDB | Dynamical time used for orbit integration and DE/SPK ephemerides. |
| UT1 | Earth-rotation time used where terrestrial orientation is needed. |

`TimeScale` converts at input and output boundaries. UTC-to-TT uses the leap
second history and `TT = TAI + 32.184 s`; TT-to-TDB uses the core's periodic
approximation. UT1 conversion uses available Earth-orientation or historical
time data. The use of a future UTC date does not provide knowledge of future
leap seconds or future measured Earth orientation.

## Earth orientation

Earth binary PCK files supply ITRF93-to-J2000 orientation and the corresponding
state transformation for optical and radar stations, topocentric ephemerides
and Earth-fixed crossing coordinates. Historical, recent and long-term
predictive files cover different epochs. When several files cover an epoch,
the kernel-loading order determines which data SPICE uses.
Outside their coverage, observed C04 or historical UT1 data support an
IAU 1976/1980 fallback. The historical path uses a nominal pole, and the
Earth-fixed fallback does not apply polar motion. Without suitable time data,
Earth-fixed coordinates cannot be calculated. The files, their coverage and
their update status appear under [Data sources](../../data-sources/).

For the time-varying Earth zonal model, Trajecta transforms the ITRF93 pole to
J2000 using PCK at the calculation epoch. If PCK does not cover the epoch, the
model falls back to C04, including its extrapolation outside the observed
records. Without C04 it uses a nominal pole. The fixed-pole option instead
uses the J2000 pole.

For TT–UT1 conversion, Trajecta uses observed C04 data where available, then
the historical `ET-UT.dat` table. These conversions are unavailable outside both
tables; the PCK does not itself supply a separate UT1 time scale. The actual
data coverage and frame model matter when comparing topocentric results or
close Earth encounters.
See [Data sources](../../data-sources/) for the files and their status.

## Orbit centre and binding

[Center](../../orbit-determination/#choosing-the-orbit-centre) selects the
origin for reporting the orbit. It does not change the integration frame
or the fitted heliocentric state.
For a relative state, Trajecta subtracts the centre's position and velocity
from the object's at the same epoch. The axes remain fixed in the mean
ecliptic and equinox of J2000 (`ECLM J2000`). The osculating elements use
the selected body's gravitational parameter `GM` from the active DE ephemeris.

Earth and the Moon have separate origins. For Mars, Jupiter, Saturn, Uranus,
Neptune and Pluto, the origin is the **system barycentre**, not the centre
of the planet's disc. This distinction matters for close satellites.

### Automatic selection

At the **output epoch**, **Auto** compares the Sun, the eight planets,
the Moon and Pluto. For each eligible body it evaluates `GM / d^2.5`, where
`d` is the object's distance from that origin, and selects the largest value.
The target itself is excluded when identified. If the required ephemeris data
or relative elements are unavailable, **Auto** keeps the heliocentric view.
An explicit choice reports an error instead.

This comparison uses neither velocity nor a search along the trajectory.
For example, **Auto** can select Earth during a fast, unbound flyby or the
Sun for an object that was temporarily bound to Earth on another date.

### Binding status and Hill radius

For a non-solar centre, let `v` be the relative inertial speed and `d` the
distance from the origin. The two-body specific energy is
`ε = v²/2 − GM/d`, displayed in km²/s². Its sign determines **Binding status**:

| Status | Energy | Instantaneous two-body orbit |
| --- | --- | --- |
| Bound | `ε < 0` | Elliptic |
| Parabolic | `ε = 0` | Parabolic |
| Unbound | `ε > 0` | Hyperbolic |

The approximate Hill radius is `R_H = D × (GM / (3 × GM_primary))^(1/3)`.
Here `D` is the instantaneous separation of the centre from its primary:
Earth for the Moon, the Sun otherwise. Both gravitational parameters come
from the same ephemeris. **Distance / Hill radius** is `d / R_H`.
Neither that ratio nor the energy at a single epoch establishes a lasting
satellite orbit.

## Temporary capture in relative motion

Relative motion accepts dates in UTC or TDB. Use TDB for dates before 1960,
where the UTC conversion is unavailable. The timeline and capture dates use the
scale selected when the trajectory was calculated.

Selecting **Calculate trajectory** in [Relative motion](../../guide/orbit-3d/#relative-motion)
finds intervals where both `ε < 0` and `d / R_H < 3`. Crossing the Hill sphere
itself (`d / R_H = 1`) is a separate event. The energy can change during an
encounter because other bodies also perturb the trajectory. The path uses
three colours: non-negative energy, negative energy inside three Hill radii,
and negative energy outside that distance. The latter remains visible but is
not included in the reported capture intervals.

The start and end times are interpolated between propagated samples. A bound
shown at the edge of the requested interval means the event continues outside
the calculation; its displayed duration is then a lower bound. Net turns are
the signed accumulated change in longitude divided by 360 degrees; angular
travel sums the absolute changes instead. Opposite motion cancels in net turns
but adds to angular travel, which can exceed one turn without a complete orbit.
The rotating count uses the Sun–planet orbital plane (Earth–Moon for the
Moon); the inertial count uses the fixed J2000 ecliptic plane. Both counts
are unavailable when the projection is singular or adjacent samples are too
widely separated in angle.

The displayed 3σ boundary-time uncertainties use the linearized fit covariance,
including fitted non-gravitational parameters. They are unavailable for clipped
or degenerate boundaries.

These results describe the sampled nominal trajectory. Short episodes between
samples can be missed; repeat the calculation with a smaller sampling step when
checking an event. The Hill radius and the displayed L1/L2 markers are
approximations.

## Related checks

The [integrator checks](../../verification/integrator-round-trip/) include
two-body and forward/backward calculations. The
[Holman](../../verification/dynamics-holman/),
[Parijskij and Ceres](../../verification/dynamics-ceres/) and
[2023 BU](../../verification/dynamics-2023bu/) pages compare selected dynamics
and variational calculations with independent implementations. Their settings
and results are specific to the cases described on those pages.
