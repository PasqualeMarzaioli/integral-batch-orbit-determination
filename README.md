# Batch Orbit Determination of the INTEGRAL Spacecraft

**Author:** Pasquale Marzaioli

This repository implements and documents a deterministic weighted batch
least-squares orbit-determination experiment for ESA's INTEGRAL spacecraft
(NORAD 27540). It predicts ground-station visibility, generates noisy
azimuth-elevation-range measurements from an SGP4/TLE synthetic reference,
estimates a six-component Cartesian state under two simplified force models,
and compares six-period free-flight predictions with the same reference.

The main result is scientific as well as numerical: more measurements make the
formal noise-only covariance much smaller, but they also expose force-model
bias. The dual-station solutions have formal position sigmas near 0.13 km while
their reference-state errors exceed 430 km. These covariances are therefore
not realistic state-error covariances for this mismatched-model experiment.

Full-precision output is in [`results.md`](results.md). The study is intended
for reproducible research and education, not operational navigation.

## 1. Experiment definition

| Quantity | Value |
|---|---|
| Initial Keplerian epoch | 2025-10-26T01:10:57.769 UTC |
| Estimation epoch | 2025-10-27T07:10:57.769 UTC |
| Final observation epoch | 2025-10-28T09:59:57.769 UTC |
| Observation cadence | 60 s |
| Random seed | 42 (`twister`) |
| Reference object | INTEGRAL, NORAD 27540 |
| Reference propagator | Aerospace Toolbox SGP4 |
| Performance horizon | Exactly 6 TLE-derived periods |

The embedded TLE has epoch 2025-10-25T04:33:33.202 UTC. Its two lines are
validated for fixed width, line number, and NORAD checksum before use. The
original retrieval URL and retrieval date were not recorded; this is a
provenance limitation, although the embedded lines make the computation
reproducible.

### Ground stations and noise

| Station | Latitude (deg) | Longitude (deg) | Altitude (km) |
|---|---:|---:|---:|
| Kourou | 5.25144 | -52.80466 | -0.01467 |
| Troll | -72.011977 | 2.536103 | 1.298 |

Both stations use

```math
\sigma_{\mathrm{az}}=\sigma_{\mathrm{el}}=0.125^\circ,
\qquad
\sigma_\rho=0.01\ \mathrm{km}.
```

The station coordinates are consistent with the retained ESA/NAIF station
kernels, notably [`kernels/estrack_v04.tf`](kernels/estrack_v04.tf) and
[`kernels/troll.tf`](kernels/troll.tf). The main script does not load SPICE.

## 2. Physical and reference models

### Two-body and J2 dynamics

The estimator integrates the Cartesian state in kilometres and seconds with
`ode113` (`RelTol = 1e-11`, `AbsTol = 1e-12`). The central acceleration is

```math
\ddot{\mathbf r}=-\mu\frac{\mathbf r}{r^3},
\qquad
\mu=398600.4418\ \mathrm{km^3\,s^{-2}}.
```

When enabled, the first zonal harmonic is added:

```math
\mathbf a_{J_2}
=
\frac{3}{2}J_2\mu\frac{R_e^2}{r^5}
\begin{bmatrix}
x(5z^2/r^2-1)\\
y(5z^2/r^2-1)\\
z(5z^2/r^2-3)
\end{bmatrix},
```

with

```math
J_2=1.08262668\times10^{-3},
\qquad
R_e=6378.137\ \mathrm{km}.
```

The implemented sign and scale were checked against the gradient of the
corresponding gravitational potential. Two-body energy and angular momentum,
and the J2 energy and axial angular momentum, remain constant to below
`8.1e-10` relative over six periods in dedicated verification runs.

### SGP4 synthetic reference

The Aerospace Toolbox propagates the embedded TLE with SGP4 and returns the
requested inertial state in GCRF. SGP4 is used as a deterministic synthetic
reference, not as physical truth and not as an operational-accuracy claim.
Its force model and fitted mean elements differ fundamentally from a Cartesian
two-body/J2 numerical trajectory; the comparison deliberately measures this
model mismatch. See [Vallado et al., AIAA 2006-6753 Rev. 3](https://celestrak.org/publications/AIAA/2006-6753/AIAA-2006-6753-Rev3.pdf)
and the MATLAB [`states` documentation](https://www.mathworks.com/help/aerotbx/ug/matlabshared.satellitescenario.satellite.states.html).

The TLE mean motion gives

```math
T=227965.985891807824\ \mathrm{s}\approx2.6385\ \mathrm{d}.
```

### Earth orientation and station geometry

Inertial positions are rotated from GCRF to Earth-fixed coordinates with the
IAU-2000/2006 transformation. The script pins measured IERS finals2000A
records at MJD 60975-60977, linearly interpolates UT1-UTC, polar motion, and
celestial-intermediate-pole corrections, and uses TAI-UTC = 37 s. Pinning the
three daily records makes the fixed 2025 experiment reproducible across MATLAB
releases while avoiding a runtime network dependency. The source records were
retrieved on 2026-07-15 from the [IERS finals2000A service](https://datacenter.iers.org/products/eop/rapid/standard/finals2000A.data).

Ignoring EOP changes visible-reference range by about 15 m RMS at Kourou in
this arc, which is larger than the assumed 10 m range sigma. The correction is
therefore material. The transformation follows the
[IERS Conventions 2010](https://www.iers.org/SharedDocs/Publikationen/EN/IERS/Publications/tn/TechnNote36/tn36.pdf)
and MATLAB [`dcmeci2ecef` documentation](https://www.mathworks.com/help/aerotbx/ug/dcmeci2ecef.html).

Station geodetic coordinates use the WGS 84 ellipsoid. For each epoch,

```math
\mathbf r_{\mathrm{ECEF}}=R_{\mathrm{GCRF}\rightarrow\mathrm{ITRF}}\mathbf r,
```

then the station-relative ECEF vector is rotated into local east-north-up
coordinates to obtain azimuth, elevation, and range. Visibility requires
elevation greater than or equal to zero.

## 3. Visibility and measurements

The initial Keplerian estimate is propagated without J2 to plan observations.
Its sampled visibility windows are:

| Station | Start (UTC) | End (UTC) |
|---|---|---|
| Kourou | 2025-10-27T18:43:57.769 | 2025-10-28T07:30:57.769 |
| Troll | 2025-10-27T08:00:57.769 | 2025-10-27T09:09:57.769 |

The planning mask is not used to decide which synthetic-reference samples
exist. Measurements are generated only where the SGP4 reference itself is
above the horizon. The two masks differ by one 60 s sample at each station;
separating them prevents sub-horizon reference data from entering the batch.

Independent zero-mean Gaussian noise is added to all three observables.
Samples whose noisy elevation falls below the horizon are then rejected. The
seed-42 accepted counts are 766 at Kourou and 69 at Troll.

![Full-arc planning azimuth and elevation. Green shading marks samples above the horizon.](plots/visibility_profiles.png)

*Figure 1. Keplerian planning geometry over the observation arc.*

![Planning azimuth and elevation around each visibility window.](plots/visibility_window_profiles.png)

*Figure 2. Close views of the Kourou and Troll planning windows.*

![Simulated range, azimuth, and elevation noise with three-sigma limits.](plots/measurement_noise_residuals.png)

*Figure 3. Accepted measurement noise relative to the SGP4 reference AER.*

## 4. Batch estimator

For selected observations `y`, the estimator minimizes the whitened residual

```math
\mathbf w(\mathbf x)=R^{-1/2}\left(\mathbf y-\mathbf h(\mathbf x)\right),
\qquad
J(\mathbf x)=\frac12\lVert\mathbf w(\mathbf x)\rVert_2^2.
```

Azimuth residuals are wrapped to `[-180 deg, 180 deg)` before whitening.
Levenberg-Marquardt (`lsqnonlin`) uses central differences on the scaled state

```math
\boldsymbol\xi
=\operatorname{diag}(10^4,10^4,10^4,1,1,1)^{-1}\mathbf x.
```

All six solves start from the independently propagated Keplerian estimate at
the estimation epoch, not from the SGP4 reference state.

### Formal covariance

For the whitened Jacobian `H = U Sigma V^T`, the script asserts full column
rank and forms

```math
P=V\operatorname{diag}(\sigma_j^{-2})V^T.
```

This is a conditional, noise-only covariance for the assumed local model. It
does not include force-model discrepancy, TLE uncertainty, station-coordinate
uncertainty, EOP uncertainty, or measurement correlations. Reduced chi-square,
reference-state errors, and the state Mahalanobis distance are reported beside
it so covariance realism is not inferred from formal precision alone.

The semimajor-axis sigma uses the analytical vis-viva gradient,

```math
a=\left(\frac2r-\frac{v^2}{\mu}\right)^{-1},
\qquad
\sigma_a=\sqrt{\frac{\partial a}{\partial\mathbf x}P
\frac{\partial a}{\partial\mathbf x}^T},
```

whose implementation is checked by central finite differences.

### Cases

| Case | Description | J2 | Range | Stations |
|---:|---|---|---|---|
| I | Troll angles | off | off | Troll |
| II | Troll angles | on | off | Troll |
| III | Troll angles and range | off | on | Troll |
| IV | Troll angles and range | on | on | Troll |
| V | Both stations, angles and range | off | on | Kourou + Troll |
| VI | Both stations, angles and range | on | on | Kourou + Troll |

## 5. Results

### Formal metrics and reference consistency

| Case | Formal position sigma (km) | Weighted RMS | Reduced chi-square | Reference position error (km) | Error / formal sigma |
|---:|---:|---:|---:|---:|---:|
| I | 89.680 | 1.002 | 1.051 | 19.037 | 0.212 |
| II | 89.679 | 1.003 | 1.052 | 22.403 | 0.250 |
| III | 7.556 | 3.937 | 15.961 | 110.856 | 14.671 |
| IV | 7.572 | 5.300 | 28.927 | 131.405 | 17.354 |
| V | 0.12998 | 12.784 | 163.829 | 430.624 | 3313.019 |
| VI | 0.13004 | 13.847 | 192.207 | 445.893 | 3428.827 |

Cases I-II fit the short angles-only pass at its assumed noise level, but their
weak geometry yields large formal uncertainty. Range removes much of that
geometric ambiguity; the resulting high reduced chi-square and very large
normalized state errors then reveal dynamics mismatch. The 0.0053 km
semimajor-axis sigmas in cases V-VI are about 5.3 m, not millimetres.

### Exact six-period prediction

The performance grid has 22,798 samples at 59.9989435167 s cadence and ends
exactly at six periods (2025-11-12T03:07:33.684 UTC).

| Case | Max position error (km) | Final position error (km) | RMS position error (km) |
|---:|---:|---:|---:|
| I | 1639.041 | 960.834 | 626.121 |
| II | 42088.636 | 42088.636 | 8866.673 |
| III | 45619.795 | 35582.573 | 10942.110 |
| IV | 45211.923 | 35224.466 | 10849.435 |
| V | 6622.218 | 4365.862 | 1404.418 |
| VI | 6544.282 | 4342.918 | 1366.607 |

The angles-only objective is nonlinear and locally weak: cases I and II reach
different nearby fits whose long-horizon behavior differs greatly. For the
range-constrained cases, both-station geometry improves prediction relative to
Troll alone, while J2 provides only a modest improvement because substantial
SGP4-versus-estimator model discrepancy remains.

Starting each simplified force model from the exact reference state isolates
that discrepancy:

| Force model | RMS position error (km) | Final position error (km) |
|---|---:|---:|
| Two-body | 1339.965 | 5061.396 |
| Two-body + J2 | 1190.412 | 4505.311 |

This control supports the interpretation that kilometre-scale prediction
growth is dominated by force-model difference, not solver failure.

![Individual position and velocity error histories for cases I-VI.](plots/individual_trajectory_errors.png)

*Figure 4. Six-period reference errors for each fitted state and force model.*

![Combined position and velocity error histories for all six cases.](plots/combined_trajectory_errors.png)

*Figure 5. Direct comparison of the six free-flight predictions.*

## 6. Verification

The reference run verifies:

1. TLE width, line numbers, and checksums;
2. exact observation and six-period endpoint alignment;
3. GCRF/Earth-fixed DCM orthogonality and pinned EOP coverage;
4. no sub-horizon synthetic-reference samples in the measurement set;
5. positive solver exit flags and rank-six whitened Jacobians;
6. covariance symmetry and positive semidefiniteness;
7. analytical semimajor-axis sensitivity against finite differences;
8. finite fitted and model-only trajectory errors.

The custom AER conversion was independently compared with Aerospace Toolbox
station AER output: the maximum range difference was 0.018 m and the maximum
angular difference was 1.5e-6 deg when both used the same EOP convention. J2
acceleration agreed with a finite-difference potential gradient to
`5.7e-9` relative.

## 7. Running the study

Requirements:

- MATLAB R2025b Update 5 (reference environment);
- Aerospace Toolbox;
- Mapping Toolbox;
- Optimization Toolbox.

From the repository root:

```matlab
integral_batch_orbit_determination
```

or non-interactively:

```bash
matlab -batch "cd('/path/to/integral_batch_orbit_determination'); integral_batch_orbit_determination"
```

The main script is self-contained. The [`functions/`](functions/) directory
mirrors its local helpers for independent reuse; the reference audit verifies
that every standalone helper body is synchronized with the main script. With
`saveFigures = true`, the script writes five 300 dpi PNG files to
[`plots/`](plots/).

```text
integral_batch_orbit_determination.m   main experiment and local functions
functions/                             synchronized reusable helper functions
plots/                                 generated reference figures
kernels/                               retained optional third-party SPICE data
results.md                             full numerical reference output
CITATION.cff                           citation metadata
```

The retained `kernels/` directory is not used by the executable study. It is
kept as supporting material and contains unmodified files originating from
the [ESA SPICE archive](https://spiftp.esac.esa.int/data/SPICE/) and
[NASA NAIF](https://naif.jpl.nasa.gov/naif/). Its files retain their embedded
metadata and remain subject to their providers' rules. NAIF explicitly permits
redistribution of its unmodified kernels under its
[SPICE usage rules](https://naif.jpl.nasa.gov/naif/rules.html).

## 8. Limitations

- The SGP4 trajectory is a synthetic model reference, not tracking truth.
- The historical TLE retrieval provenance was not preserved.
- Measurement noise is independent Gaussian noise with fixed sigmas; no bias,
  timing error, refraction, calibration error, or correlation is modeled.
- The estimator includes only central gravity and optional J2.
- Formal covariance excludes model discrepancy and is not operationally
  realistic when reduced chi-square and normalized state error are large.
- The results are one deterministic noise realization, not a Monte Carlo
  uncertainty study.

## 9. Citation

Citation metadata are provided in [`CITATION.cff`](CITATION.cff).

Recommended technical references:

- D. A. Vallado, P. Crawford, R. Hujsak, and T. S. Kelso,
  ["Revisiting Spacetrack Report #3"](https://celestrak.org/publications/AIAA/2006-6753/AIAA-2006-6753-Rev3.pdf),
  AIAA 2006-6753 Rev. 3.
- G. Petit and B. Luzum, eds.,
  [IERS Conventions (2010)](https://www.iers.org/SharedDocs/Publikationen/EN/IERS/Publications/tn/TechnNote36/tn36.pdf),
  IERS Technical Note 36.
- J. C. Dolado-Perez et al.,
  ["Covariance realism for collision avoidance"](https://conference.sdo.esoc.esa.int/proceedings/sdc8/paper/224),
  ESA Space Debris Conference.
