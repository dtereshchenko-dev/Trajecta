---
title: Developer reference
description: Source layout, command-line usage, and C++ documentation.
---

## Components

| Component | Role |
| --- | --- |
| OrbitalCore | Orbit determination, dynamics and impact-analysis APIs. |
| TrajectaUI | Qt/QML desktop application. |
| TrajectaCLI | Command-line client for the shared core. |
| StrewnField | Atmospheric entry and strewn-field simulation. |

The repository's [developer guide](https://github.com/dtereshchenko-dev/Trajecta/blob/master/DEVELOPMENT.md)
describes dependencies, runtime data, builds, tests and C++ examples.
The [CLI guide](https://github.com/dtereshchenko-dev/Trajecta/blob/master/TrajectaCLI/README.md)
documents command-line usage, and the
[StrewnField guide](https://github.com/dtereshchenko-dev/Trajecta/blob/master/StrewnField/README.md)
covers atmospheric inputs and outputs.

## Orbit views and reports

Use `FitResult::estimate(SolutionEpoch::Fit)` for the fitted heliocentric
Cartesian state and `SolutionEpoch::Output` for the state underlying the
elements. Each estimate pairs the orbit with the covariance at its own epoch.
`FitPipelineInput::outputEpochJdTdb` takes **JD TDB**, whereas
[`TrajectaCLI --epoch`](../cli/#orbit-centre-and-epoch) takes **MJD TDB**.

Given a converged `FitPipelineResult result` and a connected DE ephemeris,
the same view can supply the displayed values and the saved reports:

```cpp
const auto view = orbital_core::makeOrbitView(result);
const auto saved = orbital_core::Exporter::saveSolution(result, {}, {}, view);

const auto earth = view.withCenter(result, EphemerisPlanet::Earth);
orbital_core::Exporter::updateOrbitView(result, saved.directory, earth);
```

An empty `OrbitCenter` requests automatic selection; `EphemerisPlanet::Sun`
explicitly requests the heliocentric view. `view.center()` gives the resolved
body. `view.heliocentric` holds the shared projections, including sigmas and
covariances. `view.relative` is present for a non-solar centre and is for
reporting only. Do not pass its km and km/s vector to a heliocentric propagator.

`saveSolution` writes the [solution files](../formats/#orbit-solution) as
one batch. `updateOrbitView` checks the saved fit and changes only its
planetocentric report.

## API status

Public C++ headers live under `OrbitalCore/api/orbital_core/` and
`StrewnField/api/`. Internal `src/` headers are not a supported third-party
interface. The current API is a same-toolchain C++ interface, not a stable C
ABI across arbitrary compilers.
