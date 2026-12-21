---
title: Files and outputs
description: Observation input, solution files and calculation archives.
---

## Inputs

Trajecta reads observation files in MPC 80-column and ADES XML/PSV formats.
Open the file from the application or drag it onto the workspace. The
measurements, station codes, catalogue information and supplied uncertainties
available to the fit depend on the file. See [Observations](../../guide/observations/)
for the supported records and how to review them.

An optional `<observation_name>_init_state.json` beside the observation file
can supply a Cartesian starting state. See [Optional initial state](../../orbit-determination/#optional-initial-state)
for the filename, accepted fields and examples.

A calculation also uses external data such as planetary ephemerides and,
when enabled, catalogue corrections or asteroid perturbations. These datasets
are separate from the observation file; their status is shown in
[Data sources](../../data-sources/).

## Where results are saved

After a converged orbit fit, the desktop application and `TrajectaCLI` save
the same set of solution files under `work/<date>/<object>/`. The CLI prints
the directory after export. In the application, use the folder button in the
top bar for the solution or the button on a calculation page for that run.

On Windows, the exporter first tries `work` next to the executable. If it cannot
write there, it uses `%LOCALAPPDATA%\Trajecta\work`. An installed application
in a protected directory commonly uses the latter; a development build may use
its own `work` directory. On Linux, results normally go to
`$XDG_DATA_HOME/Trajecta/work`, or `~/.local/share/Trajecta/work` when
`XDG_DATA_HOME` is unset. The folder button shows the actual location.

The date in the folder name is the local date when the result was saved; it is
not the orbit's epoch. Re-solving the same object on the same date overwrites
the automatic solution files in that object folder. After a successful export,
obsolete automatic solution files are removed; separate calculation archives
and other files are kept. Save a copy before re-solving if you need the earlier
solution files. Individual calculation archives use separate `run-…` folders.
Those archives continue to describe their original runs, not the latest fit.
An explicitly exported `covariance.txt` is also kept and may refer to an
earlier solution.

## Orbit solution

`orbit_cartesian.txt` lists the fitted state. Use the element reports to
compare osculating orbits at the output epoch and `residuals.txt` to review
the measurements. The first line of each `orbit_*.txt` report and
`residuals.txt` identifies the format. A blank line separates it from the
title. For example:

```text
Format: v1.0

JMRD252 - keplerian orbit
Epoch: MJD 59463 TDB
Center: Sun; frame: ECLM J2000
```

### Heliocentric reports

These reports use the mean ecliptic and equinox of J2000 (`ECLM J2000`).
Distances are in AU, velocities in AU/day and angles in degrees. The epoch
applies to both the parameters and their covariance.

| File | Epoch | First six parameters, in order |
| --- | --- | --- |
| `orbit_cartesian.txt` | Fit | `x, y, z, vx, vy, vz` |
| `orbit_keplerian.txt` | Output | `a, e, i, Omega, omega, M` |
| `orbit_equinoctial.txt` | Output | `a, h, k, p, q, lambda` |
| `orbit_cometary.txt` | Output | `q, e, i, Omega, omega, true_anomaly` |

For heliocentric `e < 0.99` Trajecta writes Keplerian and equinoctial
reports. For `e ≥ 0.99` it writes the cometary report instead. The Cartesian
report is saved in either case. Equinoctial `lambda` is mean longitude and
equinoctial `q` is dimensionless, unlike the perihelion distance `q` in the
cometary report.

The parameter table lists values, 1σ uncertainties and units. Element reports
give the osculating perihelion time `Tp` in MJD TDB below the table when
defined. The Keplerian report also lists derived quantities such as `q`,
aphelion distance `Q`, period `P`, the Tisserand parameter relative to Jupiter
`T_J`, Earth MOID and orbit quality `U` when available.

For an elliptical heliocentric orbit, Trajecta computes the dimensionless
Tisserand parameter from the semimajor axis `a`, eccentricity `e` and
ecliptic inclination `i` at the output epoch:

```text
T_J = a_J / a + 2 cos(i) sqrt((a / a_J) (1 - e²))
```

Here `a_J` is fixed at 5.203363 AU. The calculation does not use Jupiter's
instantaneous distance from the Sun.

The header identifies the planetary ephemeris and distinguishes an asteroid
kernel used by the fit from one merely loaded. It records the active
non-gravitational model and which coefficients were fitted. Photometry
includes asteroid `H` and `G` or the available comet magnitudes `M1`, `M2`,
slopes `K1`, `K2` and nuclear phase coefficient. Photometric and orbital
contributions to magnitude uncertainty are reported separately.

### Covariance and precision

Only fitted non-gravitational parameters extend the six orbital coordinates
in the matrix. For example, fitting `A1` and `A2` gives an 8 × 8 covariance,
including their cross-covariances with the orbit. `A1`, `A2` and `A3` use
AU/day² and `DT` uses days, even in a planetocentric report.

The matrix is **already objective-scaled**. The header gives the factor
that was applied to the formal covariance. Read the rows and columns in
the labelled order, using the product of their units. The inverse, when
given, is the inverse of this scaled matrix. The covariance modes and
weak direction depend on the chosen coordinates and units.
See [Uncertainty](../uncertainty/#reading-the-matrix).

`Covariance: unavailable` means that there is no usable matrix for that
report. It does not imply zero uncertainty. The orbital parameters and
matrix entries retain numerical precision; derived quantities, magnitudes
and residuals are rounded for display.

### Planetocentric report

When [Center](../../orbit-determination/#choosing-the-orbit-centre) resolves
to a body other than the Sun, `orbit_planetocentric.txt` accompanies the
heliocentric reports. Its header gives the actual origin, `ECLM J2000` axes,
`Selection: auto` or `Selection: manual` and `GM` in km³/s².

| Section | Epoch | Contents |
| --- | --- | --- |
| Elements | Output | Classical and, when defined, equinoctial elements with their own covariances. Distances are in km, angles in degrees and periods in days. |
| Planetocentric dynamics | Output | Two-body specific energy, binding status, Hill radius and distance in Hill radii. |
| State vector at fit epoch | Fit | Relative position in km, velocity in km/s and Cartesian covariance. |

Each matrix can be unavailable independently. For relative `e ≥ 0.99`, the
classical matrix uses `q` and true anomaly instead of `a` and mean anomaly.
Use the matrix labels: extra rows such as apoapsis distance and period are
derived values, not fitted dimensions.

Changing **Center** in the application updates just this report. Returning
to the Sun removes it. Trajecta checks that the saved heliocentric solution
still matches the displayed fit. Before replacing or removing an existing
planetocentric report it also checks the format line and object title.
If the check fails, the view can change while the file remains untouched.

### Observations and residuals

`residuals.txt` starts with the observation counts, convergence status,
RMS values, weight profile and clipping results. The fixed-width optical
table lists the submitted coordinates, precision, adopted uncertainties,
biases, residuals, photometry and station. Date accuracy is in days.
Angular residuals are in arcseconds, with right ascension projected as
`Δα cos δ`. The final `A` and `M` flags refer to astrometry and photometry
separately.

An `S s` continuation gives the satellite observer's geocentric equatorial
position in km (unit code `1`). An `O v` continuation gives the roving
observer's longitude, latitude and height. Neither is another observation.
Radar channels appear in a separate table as range (`R`, km) or range rate
(`V`, km/day), with transmitting and receiving stations.

### Accompanying files

| File | Purpose |
| --- | --- |
| Original observation filename | Unmodified copy of the input, including observations excluded from the fit. Use this file to refit. |
| `Trajecta.ini` | Effective fit settings, solution format and ephemeris details. |
| `gaia_fpr.json` | Gaia FPR response when these measurements were added. Keep it with the observations and `Trajecta.ini`. |
| `initial_orbit.json` | Supplied starting state converted to heliocentric `ECLM J2000`. This is not the fitted orbit. |
| `fit_summary.txt` | Additional summary when a nominal Earth entry or an error in that calculation is available. |

An automatic initial-orbit search does not produce `initial_orbit.json`.
To supply a starting vector for another fit, follow the
[initial-state naming convention](../../orbit-determination/#optional-initial-state).
The optional Core export `covariance.txt` is not part of the automatic set.

## Ephemerides and close approaches

Each completed ephemeris calculation is saved in
`Ephemerides/run-…` inside the solution folder:

- `ephemeris.txt` is the readable table with calculation settings and units.
- `result.json` contains the numerical result and its metadata.

The text table follows the selected display columns and also includes the
available uncertainty columns. The folder button on the ephemeris page opens
the saved run.

Completed close-approach searches are saved under `CloseApproaches/run-…`.
`encounters.txt` is the readable encounter catalogue; `result.json` records
the numerical result and configuration, and `report.html` provides the
interactive distance plot and encounter table. The results table can use
different display units, so check the file headers when using exported values.
For the JSON fields and units, see the
[Close-approach archive reference](../close-approaches-archive/).

## Risk calculations

Each orbital MC run is stored in `MC/run-…`, and each MOV run in `MOV/run-…`.
The run folder contains a `result.json` numerical archive and a `report.html`
for viewing the results. The orbital MC archive also includes a copy of the
source solution information used for that run. Open the report or folder from
the corresponding results view.

An atmospheric run is stored under `Atmosphere/run-…`. Its `entries.json`,
`source.json` and `launch.json` record the input states, their provenance and
the launch configuration. The `results` folder contains the simulation output,
including a summary and the individual-run, impact and breakup data. When maps
are produced, their files and HTML view are under `results/maps`.

For the fields in the orbital and atmospheric handoff archives, see the
[Monte Carlo archive reference](../mc-archive/).
