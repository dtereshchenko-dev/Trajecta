# Trajecta — Orbit Determination and Impact Risk Analysis Software

![Trajecta: orbit determination and impact analysis](.github/assets/banner.jpg)

Trajecta is a desktop application for determining the orbits of asteroids and
comets and exploring close approaches and impact scenarios. It combines orbit
fitting, uncertainty analysis, ephemerides, covariance and observation Monte
Carlo, the Manifold of Variations (MOV), and atmospheric Monte Carlo in one
workspace.

The aim is to make serious orbit determination and impact analysis accessible
through an intuitive, interactive workspace. Trajecta draws inspiration from
established tools such as Find_Orb and OrbFit, as well as the methods they use.

Trajecta is in active development and testing. If you encounter a bug or
unexpected behavior, please [open an issue](https://github.com/dtereshchenko-dev/Trajecta/issues)
with the steps to reproduce it.

**Downloads:** Windows and Linux installers are available on
[GitHub Releases](https://github.com/dtereshchenko-dev/Trajecta/releases).
For a source build, see the [developer guide](DEVELOPMENT.md#build).

**Documentation:** Read the [Trajecta user guide and technical reference](https://dtereshchenko-dev.github.io/Trajecta/docs/).

## Key features

- Import MPC 80-column and ADES XML/PSV observations, with optional Gaia FPR data.
- Determine and refine orbits with observation weighting, debiasing and
  configurable non-gravitational models.
- Inspect residuals and covariance, visualize orbits and generate ephemerides.
- Search for close approaches to planets and the Moon, with configurable
  reporting distances and an interactive distance report.
- Explore boundary crossings with covariance and observation Monte Carlo or
  the Manifold of Variations (MOV).
- Model atmospheric entry, fragmentation and dark flight with atmospheric Monte Carlo.

## Getting started

1. Install Trajecta and check **Data sources** and the fit settings.
2. Open an MPC or ADES observation file, or drag it into the application.
   Processing starts automatically; review observations if prompted.
3. Once the fit finishes, inspect the solution, residuals and covariance; generate ephemerides or
   close approaches.
4. Use Risk Monitor for a suitable solution and review the resulting reports.

Calculation settings and runtime data availability are accessible under
**Settings** and **Data sources**. See [Data sources](https://dtereshchenko-dev.github.io/Trajecta/docs/data-sources/)
for Earth-orientation files, their coverage and updates.

## Orbit determination

Load observations in MPC 80-column or ADES XML/PSV format, determine and refine
an orbit, and inspect the solution, observation residuals and fitted
non-gravitational parameters.

For numbered asteroids, Gaia FPR observations can be downloaded from the Gaia
Archive and included in a new fit.

![Orbit solution and observation residuals in Trajecta](.github/assets/screenshots/orbit-solution.png)

Explore the fitted covariance and correlations between orbital and estimated
non-gravitational parameters.

![Solution correlation matrix in Trajecta](.github/assets/screenshots/correlation.png)

## Orbit visualization and ephemerides

View an object's osculating orbit alongside the planets, generate ephemerides
and search for close approaches.

![3D visualization of an asteroid orbit and the planets](.github/assets/screenshots/orbit-3d.png)

Explore motion relative to a planet, including temporary capture intervals.
Here, comet 147P/Kushida–Muramatsu is shown during its historical capture by
Jupiter:

![147P's trajectory relative to Jupiter during its temporary capture](wiki/src/assets/orbit-3d/147p-jupiter.png)

## Impact analysis

The Risk Monitor supports covariance Monte Carlo, observation Monte Carlo and
the Manifold of Variations (MOV). Results can be inspected in the application
and in interactive HTML reports.

For suitable near-Earth solutions, the solution view can also show the
nominal orbit's crossing of the 50 km Earth boundary shortly after the solution
epoch. This is a deterministic propagation, not an impact probability or an
atmospheric simulation. The search is limited; absence of a displayed entry
does not rule out an impact.

Both orbital Monte Carlo modes support non-gravitational models. Covariance MC
samples the orbital state and fitted non-gravitational parameters together,
including their correlations; observation MC refits the configured parameters
for each perturbed observation set. MOV currently uses gravity-only dynamics.

Orbital Monte Carlo and MOV can map boundary crossings, as in these simulations of
the historical impactor 2019 MO:

![Covariance Monte Carlo atmospheric boundary crossings for 2019 MO](.github/assets/screenshots/earth-mc.png)

![MOV Earth surface boundary crossings for 2019 MO](.github/assets/screenshots/mov-map-wide.png)

These maps show simulated boundary crossings, not meteorites on the ground.
Earth imagery: Esri, Vantor, Earthstar Geographics, GIS User Community.

Orbital Monte Carlo can also show simulated crossings on the Moon, as in this
example for 2024 YR4:

![Simulated lunar surface crossings for 2024 YR4](.github/assets/screenshots/moon-mc.png)

Lunar imagery: LRO WAC mosaic, NASA / GSFC / ASU / USGS.

## Atmospheric entry

Atmospheric Monte Carlo uses StrewnField to model Earth entry, fragmentation,
ablation and dark flight. It produces numerical archives, GIS exports and
interactive reports.

## Numerical model

The dynamics include the Sun, planets, Moon and Pluto, with planetary positions
from the selected DE440 or DE441 planetary ephemeris and optional perturbations from the SB441-N16 asteroid ephemeris.
The model includes EIH relativistic corrections and solar J2. Within 0.1 AU of
an enabled planet, Trajecta applies configurable zonal harmonics for Earth
and automatic zonal harmonics for Mars, Jupiter, Saturn, Uranus and Neptune.
RA15 and IAS15 integrators and non-gravitational models are available.

## Limitations and development status

- MOV currently uses gravity-only RA15 dynamics for ground-based optical
  observations; observation arcs and prediction horizons are limited to 30 days.
- LOV tracing and virtual-impactor refinement are under development in the core
  and are not available as a Risk Monitor UI mode.
- Atmospheric simulation results are conditional on the supplied entry states;
  they are not a new estimate of orbital impact probability.

## Verification

The documentation records the inputs, methods and results of selected checks:

- [Dynamics and state transition matrix](https://dtereshchenko-dev.github.io/Trajecta/docs/verification/dynamics-holman/):
  propagation of 3666 Holman compared with ASSIST under selected matching forces.
- [Integrator checks](https://dtereshchenko-dev.github.io/Trajecta/docs/verification/integrator-round-trip/):
  analytic two-body cases and forward/backward propagation with RA15 and IAS15.
- [2019 MO MOV](https://dtereshchenko-dev.github.io/Trajecta/docs/verification/2019-mo/):
  sampled solutions and crossing distributions compared with OrbFit.
- [2023 CX1](https://dtereshchenko-dev.github.io/Trajecta/docs/verification/2023-cx1/)
  and [2008 TC3](https://dtereshchenko-dev.github.io/Trajecta/docs/verification/2008-tc3/):
  orbit and retrospective atmospheric comparisons with published observations.

Each comparison covers the configurations described on its page. The
[verification map](https://dtereshchenko-dev.github.io/Trajecta/docs/verification/map/)
also lists existing tests and areas that need further independent checks.

## Testing and feedback

We welcome testing by astronomers, observers and researchers, especially
comparisons of orbit solutions, ephemerides and impact-analysis results with
other tools or observations. For a bug or numerical discrepancy, please
[open an issue](https://github.com/dtereshchenko-dev/Trajecta/issues) and
include the input data, settings, steps to reproduce and relevant results.

## For developers

The [developer guide](DEVELOPMENT.md) covers the project structure, C++ API,
impact-monitoring interfaces, dependencies, runtime data, building and tests.

- [TrajectaCLI](TrajectaCLI/README.md) — command-line tool for development and testing.
- [StrewnField](StrewnField/README.md) — atmospheric jobs, physics and reports.
- [MC archive reference](https://dtereshchenko-dev.github.io/Trajecta/docs/reference/mc-archive/).

## License

See [GPL-3.0-or-later](LICENSE) and the project notice in
[`TrajectaUI/LICENSE`](TrajectaUI/LICENSE). Third-party
attributions in [`TrajectaUI/THIRD_PARTY.md`](TrajectaUI/THIRD_PARTY.md).
