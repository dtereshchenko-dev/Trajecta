---
title: Orbit Determination
description: Observation preparation, fitting, and interpreting a solution.
---

Trajecta determines asteroid and comet orbits from optical and radar
observations in MPC 80-column and ADES XML/PSV files. This guide uses 2020 VV
to explain the solution screen, estimates non-gravitational parameters for
Apophis, and adds Gaia FPR observations to a solution for (12104) Chesley.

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
method was used.

## Overview

![2020 VV solution overview with fit summary, residuals and orbital elements](../../assets/orbit-determination/2020vv-overview.png)

### Fit summary

The figures at the top give a quick view of the fitted observations:

| Field | Meaning |
| --- | --- |
| RMS | Unweighted root-mean-square optical residual, in arcseconds. |
| Normalized RMS | Weighted residual measure without units. |
| Observations | Number included in the fit out of the total, with the number of stations. |
| Observation arc | Time between the first and last observations. |
| Solution epoch | Epoch of the displayed orbital elements, in MJD TDB. |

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

The right-hand table shows the fitted orbital elements and their estimated
uncertainties, `σ`, at the solution epoch. These uncertainties use the scaled
fit covariance; see [Uncertainty](../reference/uncertainty/#fit-covariance).
For 2020 VV, the **Keplerian** view
includes semimajor axis `a`, eccentricity `e`, inclination `i`, ascending node
`Ω`, argument of perihelion `ω` and mean anomaly `M`. **Equinoctial** displays
the same orbit in another element set. For cometary solutions, the alternative
**Cometary** view includes perihelion distance and true anomaly.

Below the elements, **Non-gravitational** shows whether that model is enabled
and, when applicable, its parameters. **All parameters and vectors** opens
the detailed orbital elements, derived quantities and Cartesian state vector.
Where available, the detailed tables show uncertainties at the displayed
solution epoch, including those propagated to the output state. A dash means
that an uncertainty is unavailable or not estimated.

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

## Covariance

Open **Covariance** to inspect uncertainty in the fitted parameters. Choose
**Correlation** to see how pairs of parameters vary together, or **COV** to
view covariance values. The basis selector switches between equinoctial
elements and the Cartesian state when both are available.

![2020 VV correlation matrix](../../assets/orbit-determination/2020vv-correlation.png)

![2020 VV covariance matrix](../../assets/orbit-determination/2020vv-covariance.png)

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

The bundled `examples/NEO/Apophis.psv` contains observations of (99942)
Apophis. This example estimates two non-gravitational coefficients using the
inverse-square model.

1. Open the Apophis observation file and obtain an orbit solution.
2. Open **Settings → Non-gravitational**, enable **Include in fit**, select
   **Inverse square** under **Model g(r)** and choose **A1 + A2** under
   **Estimated coefficients**.
3. Select **Apply and re-solve**. The **Non-gravitational** section of the
   overview shows the fitted values and their estimated uncertainties. A3 is fixed
   in this configuration.

![Apophis solution with inverse-square A1 and A2](../../assets/orbit-determination/apophis-a1-a2-overview.png)

The screenshot shows a calculation with Pluto disabled under **Forces**.
Other choices, including weights and the observation selection, also affect the
result.

Select **All parameters and vectors** to see the coefficients' statuses and
their `|value| / σ` ratios alongside the state vector and photometric data:

![Apophis orbital parameters and fitted non-gravitational coefficients](../../assets/orbit-determination/apophis-a1-a2-details.png)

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

In the example below, the initial solution has 6,351 included observations
out of 6,376:

![Chesley orbit solution before adding Gaia FPR](../../assets/orbit-determination/chesley-before-gaia.png)

After adding Gaia FPR, the solution includes 6,810 of 6,835 observations;
the header reports 459 Gaia FPR measurements:

![Chesley orbit solution after adding Gaia FPR](../../assets/orbit-determination/chesley-after-gaia.png)

These figures describe the observations and settings used for the screenshots;
your result can differ with another input file or fit configuration.

The Gaia action requires a numbered asteroid, enabled observation weighting
and records available in the archive. Archive availability can change, and
the request may take time if the service is busy.

For the other force and observation options, see
[Configure an orbit fit](../guide/fit-settings/). The working folder for the
current solution can be opened with the folder icon in the top bar.
