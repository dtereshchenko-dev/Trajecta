---
title: Command-line interface
description: Fit an orbit, choose the element centre and epoch, and locate the saved solution.
---

`TrajectaCLI` uses the same fitting and export code as the desktop application.
It accepts MPC 80-column and ADES XML/PSV observations. It checks for an
[initial state](../../orbit-determination/#optional-initial-state) beside
the input file, but does not read the desktop application's fit preferences.

## Orbit centre and epoch

These examples use paths relative to the repository root:

```sh
TrajectaCLI data/examples/NEO/2020VV.xml --center auto
TrajectaCLI data/examples/init_state/JMRD252.txt --center Jupiter --epoch 59463
```

The second command reads `JMRD252_init_state.json` and explicitly selects
the Jupiter system barycentre at MJD 59463 TDB. The
[JMRD252 example in the desktop application](../../orbit-determination/#jmrd252-orbit-relative-to-jupiter)
shows how **Auto** selects the same centre.

| Option | Effect |
| --- | --- |
| `--center auto` | Default. [Select the origin](../dynamics/#automatic-selection) at the output epoch. |
| `--center <body>` | Use `Sun`, `Moon`, `Mercury`, `Venus`, `Earth`, `Mars`, `Jupiter`, `Saturn`, `Uranus`, `Neptune` or `Pluto`. Names are case-insensitive. |
| `--epoch <mjd>` | Set the output epoch in MJD TDB for all element sets, their covariances and sigmas. The fitted Cartesian vector and covariance stay at the fit epoch. |
| `--state-at <mjd>[,<mjd>...]` | Print additional **heliocentric** Cartesian states in AU and AU/day at the requested MJD TDB epochs. |

`--center` changes the reported coordinates, not the force model or the
target of a risk calculation. Use `--survey-planet` to set the survey target.

## Output

The summary identifies the resolved centre, automatic or manual selection,
frame and output epoch. After convergence, `Fit export written to:` gives
the [solution directory](../formats/#orbit-solution). A non-solar centre
adds `orbit_planetocentric.txt` alongside the heliocentric reports.
Re-running the same object on the same day can replace those reports.
`--residuals <file>` writes a separate residual table; it does not set the
path of the automatic `residuals.txt` report.

The CLI checks the [ephemerides folder](../../data-sources/#where-files-are-stored)
for DE440 before DE441. Check the actual ephemeris and force settings in the
reports when comparing a run with the desktop application.

For other options run `TrajectaCLI --help`. For build instructions, see the
[TrajectaCLI README](https://github.com/dtereshchenko-dev/Trajecta/blob/master/TrajectaCLI/README.md).
The existing JSON-based atmospheric interface is described in the
[StrewnField README](https://github.com/dtereshchenko-dev/Trajecta/blob/master/StrewnField/README.md).
