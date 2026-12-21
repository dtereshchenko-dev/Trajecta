---
title: Orbit Determination
description: Observation preparation, fitting, and interpreting a solution.
---

Trajecta determines asteroid and comet orbits from optical and radar
observations in MPC 80-column and ADES XML/PSV files. This guide uses 2020 VV
to explain the solution screen, shows JMRD252 relative to Jupiter, estimates
non-gravitational parameters for Apophis and adds Gaia FPR observations to
a solution for (12104) Chesley.

## Solve 2020 VV

1. In **Settings**, leave the non-gravitational model off for this example.
   Check the required sources in **Data sources**.
2. Open `examples/NEO/2020VV.xml` from the installation folder, or drag the
   file into Trajecta. Processing starts when the file is opened. If the
   observation review appears, review the measurements and continue.
3. Once the fit finishes, open **Solution**. The fit status appears beside
   the object name. A converged fit is ready to inspect; if it did not
   converge, review the observations and settings before using the result.

The numbers shown depend on the observations and settings used for the fit.
See [Getting Started](../getting-started/) for installation and the first run.

### Optional initial state

To supply an initial Cartesian state, place a JSON file next to the observations.
Use the observation filename without its final extension followed by
`_init_state.json`: for example, `object.psv`, `object.xml` or `object.txt`
uses `object_init_state.json`. Trajecta checks for it on each solve and re-solve.
It is a starting estimate, not a fitted orbit; the selected force model,
observation weights and selection still apply.

All of the following fields are required. String values are case-sensitive.

| Field | Accepted values | Meaning |
| --- | --- | --- |
| `epoch.value` | Finite number | Epoch of the state. |
| `epoch.format` | `JD`, `MJD` | Format of the numeric epoch. |
| `epoch.scale` | `TT`, `TDB`, `UTC` | Time scale of the epoch. |
| `center` | `Sun`, `Earth` | Origin of the position and velocity vectors. |
| `frame` | `EQUM J2000`, `ECLM J2000` | Equatorial or ecliptic J2000 axes, respectively. |
| `position_unit` | `AU`, `km` | Unit of each position component. |
| `velocity_unit` | `AU/day`, `km/s` | Unit of each velocity component. |
| `position` | Array of three finite numbers | Cartesian position `[x, y, z]`. |
| `velocity` | Array of three finite numbers | Cartesian velocity `[vx, vy, vz]`. |

For example, a heliocentric state in equatorial J2000 coordinates:

```json
{
  "epoch": {"value": 2454710.89569572, "format": "JD", "scale": "TT"},
  "center": "Sun",
  "frame": "EQUM J2000",
  "position_unit": "AU",
  "velocity_unit": "AU/day",
  "position": [19.862281161512, -2.970386735580, -1.623653843960],
  "velocity": [0.000396154933000, 0.003119632771205, 0.001330949998025]
}
```

An Earth-centered state can instead use kilometres, kilometres per second and
a UTC epoch. These values illustrate the format; they are not a solution for a
particular object:

```json
{
  "epoch": {"value": 61000.0, "format": "MJD", "scale": "UTC"},
  "center": "Earth",
  "frame": "EQUM J2000",
  "position_unit": "km",
  "velocity_unit": "km/s",
  "position": [7000.0, 0.0, 0.0],
  "velocity": [0.0, 7.5, 1.0]
}
```

If the file is missing or its format or state is invalid, Trajecta uses
automatic initial orbit determination. Converting a valid Earth-centered state
also requires a connected planetary ephemeris covering its epoch; if that
conversion fails, the solve reports an error. After a successful solution,
**Initial state: File** or **Initial state: Automatic** shows which starting
method was used. The JSON `center` describes the input vector only. It does
not restrict the [orbit centre](#choosing-the-orbit-centre) you can display
after the fit.

## Overview

![2020 VV solution overview with fit summary, residuals and orbital elements](../../assets/orbit-determination/2020vv-overview.png)

### Fit summary

The figures at the top give a quick view of the fitted observations:

| Field | Meaning |
| --- | --- |
| RMS / Optical RMS | Unweighted root-mean-square optical residual, in arcseconds. The label changes to **Optical RMS** when the input includes radar observations. |
| Normalized RMS | Weighted residual measure without units. |
| Observations | Number used out of the total, with the number of stations contributing to the fit. |
| Observation arc | Time between the first and last observations used in the fit. |
| Initial state | **Automatic** for an initial orbit determined from the observations, or **File** for a supplied starting vector. |

The two RMS values answer different questions: the first describes residuals
on the sky; the second also reflects the adopted observation weights. Check
the residuals and observation selection alongside either value.

### Observation residuals

The **Scatter** plot compares residuals in right ascension, `Δα cos δ`, and
declination, `Δδ`. Included observations are teal and excluded observations
are red. The reference circles show the RMS and three times the RMS; they are
not boundaries of an impact probability region.

Switch to **By time** to see how the residuals change across the observation
arc. Select a point to inspect an observation. The **Residuals by station**
table below the plot helps identify stations with larger residuals or a
systematic offset; use **All observations** to open the observation list.
In either plot, use the mouse wheel to zoom around the pointer and drag to pan;
the reset control restores the initial view.

### Nominal orbit

The **Epoch** beside **Nominal orbit** applies to the elements and their
estimated uncertainties, `σ`. In the screenshot, **Auto · Sun** means the
elements are heliocentric, at MJD 59200.0 TDB. The uncertainties use the
scaled fit covariance; see [Uncertainty](../reference/uncertainty/#fit-covariance).

For 2020 VV, the **Keplerian** view includes semimajor axis `a`,
eccentricity `e`, inclination `i`, ascending node
`Ω`, argument of perihelion `ω` and mean anomaly `M`. **Equinoctial** displays
the same orbit in another element set when available. For heliocentric
eccentricity `e ≥ 0.99`, the **Cometary** view uses perihelion distance
and true anomaly. This choice depends on the orbit, not the object's name.

Under **Solution and dynamics**, **Orbit quality U** estimates the uncertainty
of the heliocentric orbit on a scale from 0 (least uncertain) to 9 (most
uncertain). Trajecta derives it from the fit covariance for elliptical orbits,
so it can differ from the MPC value. It is not an impact probability.

**Non-gravitational** shows whether the model is enabled and, when applicable,
its parameters. **All parameters and vectors** opens
the detailed orbital elements, derived quantities and Cartesian state vector.
The elements and their uncertainties refer to the **output epoch**. The
Cartesian vector and its uncertainties refer to the **fit epoch**, shown
above the vector. Both epochs are in MJD TDB and can differ. A dash means
that a value or uncertainty is unavailable or not estimated.

The **Photometry** section shows H and G for asteroids, or M1, M2 and the
adopted model parameters for comets. The `σ phot.` and `σ orbit` columns are
separate formal contributions from magnitude errors and orbital covariance;
neither is a complete physical uncertainty. See
[Photometry](../reference/photometry/) for the assumptions and measurement selection.

**Earth MOID** is the minimum distance between the osculating orbit curves;
it is not the predicted distance at a future encounter. **PHA status** is a
classification based on the available orbital and brightness information,
not an impact prediction. **All planets** opens the corresponding MOID table.
For a nominal trajectory that enters the 50 km Earth boundary within 60 days
after the last accepted observation, a **Nominal Earth entry** block shows the
time and coordinates. Absence of this block does not rule out an impact outside
that interval. If the check fails, the solution displays the error.

### Choosing the orbit centre

In **Solution → Overview → Nominal orbit**, use **Center** to choose **Auto**,
**Sun**, the **Moon**, a planet or **Pluto**. The selection changes how the
same solution is expressed. It does not repeat the fit, change the forces or
alter the residuals.

- **Auto** shows the selected body next to the control, for example
  **Auto · Earth**. It compares the bodies at the output epoch only. A close
  passage on another date does not change this choice.
- **Sun** shows heliocentric elements even during a close encounter.
- Choose a body explicitly to inspect its relative orbit, including an
  unbound flyby. Check the origin below the selector: for example, **Jupiter**
  means the Jupiter system barycentre.

In the planetocentric view, distances are in km and velocities in km/s.
The axes remain ecliptic J2000. At `e ≥ 0.99` the table shows periapsis
distance `q` and true anomaly `ν` in place of `a` and `M`. The badges beside
the object name identify the centre and the shape of the relative orbit.

**Planetocentric dynamics** shows the two-body energy, **Binding status**,
Hill radius and distance in Hill radii at the output epoch. **Bound** means
negative energy at that instant. To check how long it lasts, select
**View relative motion**, set the interval and choose **Calculate trajectory**.
Opening the view alone does not run a [capture search](../guide/orbit-3d/#temporary-capture).

The [planetocentric report](../reference/formats/#planetocentric-report)
follows the selected centre. The heliocentric reports remain available.
See [Orbit centre and binding](../reference/dynamics/#orbit-centre-and-binding)
for the selection rule and the meaning of each status.

### JMRD252: orbit relative to Jupiter

Open `examples/init_state/JMRD252.txt` with `JMRD252_init_state.json` in the
same folder. Leave the non-gravitational model off and **Center** set to
**Auto**. The two labels in **Overview** refer to different stages:

- **Initial state: File** confirms that the fit started from the heliocentric
  vector in the JSON file (`Sun`, `EQUM J2000`).
- **Auto · Jupiter** means Trajecta selected the Jupiter system barycentre
  for the displayed orbit. The axes are ecliptic (`ECLM J2000`).

![JMRD252 overview with all 27 observations used, Auto · Jupiter selected and binding status Bound](../../assets/orbit-determination/jmrd252-overview.png)

In this fit, the two-body energy is −2.6904 km²/s² and the distance is
0.4512 Hill radii. **Bound** describes the energy at the output epoch.
To compare with the heliocentric orbit, switch **Center** to **Sun**.
The elements change, but the RMS for the 27 observations remains 0.18396 arcsec.

Set **Center** back to **Auto** and select **All parameters and vectors**.
The Keplerian elements and derived quantities refer to MJD 59463.0 TDB.
The **State vector** has its own **Fit epoch**, about MJD 56069.46 TDB.
Both sets of values are relative to the Jupiter system barycentre at their
respective epochs.

![JMRD252 orbital parameters showing the output epoch above the elements and the fit epoch beside the state vector](../../assets/orbit-determination/jmrd252-details.png)

## Covariance

Open **Covariance** to inspect uncertainty in the fitted parameters. Choose
**Correlation** to see how pairs of parameters vary together, or **COV** to
view covariance values. This tab always shows the **heliocentric** solution.
When both bases are available, switching from **Cartesian state** to
**Equinoctial elements** also switches from the fit epoch to the output epoch.
For matrices relative to another body, use `orbit_planetocentric.txt`.

For 2020 VV, **Equinoctial elements** shows the correlations at the output
epoch, MJD 59200.0 TDB, the same epoch as in **Nominal orbit**.

![Correlations between the equinoctial elements of 2020 VV at the output epoch](../../assets/orbit-determination/2020vv-correlation.png)

Switch to **Cartesian state** to see the correlations between position and
velocity components at the fit epoch, about MJD 59169.77 TDB in this example.
Both views describe the same fit. Select **COV** to display the covariance
matrix in the current basis.

![Correlations between the Cartesian position and velocity components of 2020 VV at the fit epoch](../../assets/orbit-determination/2020vv-cartesian-correlation.png)

Select a matrix cell to see the correlation, covariance and the estimated
uncertainty of each parameter. The **Weak direction** panel describes the
least-constrained direction shown by the solution. Check the epoch and units
displayed on the page when comparing values.

## Residuals

The **Residuals** tab provides time plots for right ascension and declination,
plus a residual distribution. Use them to look for trends, clusters or
outliers that may be harder to see in the overview scatter plot. Included and
excluded optical observations are shown separately.
Each time plot can be zoomed with the mouse wheel and panned by dragging;
its reset control restores the initial view independently of the other plot.

![2020 VV residuals over time and their distribution](../../assets/orbit-determination/2020vv-residuals.png)

To inspect or change the observation selection, open **Observations**; see
[Review observations](../guide/observations/) for the available controls.

## Apophis: fit A1 and A2

The bundled `examples/NEO/Apophis.psv` contains optical and radar observations
of (99942) Apophis, shown as **2004 MN4**. Use the
[inverse-square model](../reference/dynamics/#non-gravitational-acceleration)
to fit the radial coefficient `A1` and the transverse coefficient `A2`.

1. Open the Apophis observation file and obtain an orbit solution.
2. Open **Settings → Non-gravitational**, enable **Include in fit**, select
   **Inverse square** under **Model g(r)** and choose **A1 + A2** under
   **Estimated coefficients**.
3. Select **Apply and re-solve**. In **Overview**, check **Non-gravitational**
   under **Solution and dynamics**. The table shows the fitted values of
   `A1` and `A2` in AU/day² with their 1σ uncertainties. `A3` remains fixed.

![Apophis solution showing the inverse-square model with A1 and A2 fitted and A3 fixed](../../assets/orbit-determination/apophis-a1-a2-overview.png)

This fit used 9,457 of 9,565 observations. The **Optical RMS** of
0.48270 arcsec describes only the angular residuals. Radar delay and Doppler
measurements contribute to the fit but not to this optical statistic.

Select **All parameters and vectors** to inspect the Cartesian state at the
fit epoch, the photometric parameters and the estimated diameter ranges for
different geometric albedos.

![Apophis derived quantities, state vector at the fit epoch, photometry and estimated size by albedo](../../assets/orbit-determination/apophis-a1-a2-details.png)

Scroll below **Estimated size** to **Non-gravitational**. For each fitted
coefficient, `|value| / σ` gives its absolute value in units of its formal
uncertainty.

## Chesley: add Gaia FPR

This example uses optical observations of the numbered main-belt asteroid
(12104) Chesley, also designated 1976 DU. The non-gravitational model is off.

1. Enable observation weighting in **Settings → Fit** and check that
   **Include in fit** is off under **Non-gravitational**. Apply the settings.
2. Open an MPC or ADES observation file for Chesley, such as
   `12104_Chesley_ADES.xml`, and obtain an orbit solution. This file is not
   currently included in the bundled examples.
3. With an internet connection, select **Add Gaia FPR and re-solve**. Trajecta
   requests the available observations and recalculates the solution.
4. Compare the observation count, residuals and orbital uncertainties with
   the solution before Gaia was added.

**Before Gaia FPR**, the **Add Gaia FPR and re-solve** button is visible
above the fit summary.

![Chesley before Gaia FPR, with 6,091 of 6,376 observations used](../../assets/orbit-determination/chesley-before-gaia.png)

**After adding Gaia FPR**, the header shows **Gaia FPR: 459** in place
of the button.

![Chesley after adding 459 Gaia FPR measurements, with 6,529 of 6,835 observations used](../../assets/orbit-determination/chesley-after-gaia.png)

| Fit summary | Before Gaia FPR | After Gaia FPR |
| --- | ---: | ---: |
| Observations used / total | 6,091 / 6,376 | 6,529 / 6,835 |
| RMS (arcsec) | 0.68858 | 0.66792 |
| Normalized RMS | 0.77986 | 0.77213 |
| Semimajor axis uncertainty (1σ, AU) | 5.589 × 10⁻⁹ | 1.274 × 10⁻⁹ |

The header counts all 459 Gaia FPR measurements. The fit used 438 more
observations overall. To see which Gaia measurements were included, open
[Observations](../guide/observations/) and filter by station `258`.

These figures describe the observations and settings used for the screenshots;
your result can differ with another input file or fit configuration.

The Gaia action requires a numbered asteroid, enabled observation weighting
and records available in the archive. Archive availability can change, and
the request may take time if the service is busy.

For the other force and observation options, see
[Configure an orbit fit](../guide/fit-settings/). The working folder for the
current solution can be opened with the folder icon in the top bar.
