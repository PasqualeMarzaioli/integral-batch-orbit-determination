# Results — INTEGRAL Batch Orbit Determination

**Author:** Pasquale Marzaioli

This file records the numerical output of a deterministic run of
`integral_batch_orbit_determination.m` (random seed 42). All quantities use
kilometres and seconds unless noted.

## Run configuration

| Quantity | Value |
|---|---|
| Spacecraft | INTEGRAL (NORAD 27540) |
| TLE epoch / lines | Embedded in the main script |
| Initial Keplerian epoch | 2025-10-26T01:10:57.769 UTC |
| Estimation epoch | 2025-10-27T07:10:57.769 UTC |
| Final observation epoch | 2025-10-28T10:00:00.000 UTC |
| Measurement cadence | 60 s |
| Random seed | 42 |
| Angular noise (1σ) | 0.125° (both stations) |
| Range noise (1σ) | 0.01 km (both stations) |
| Earth μ | 398600.4418 km³/s² |
| Earth J₂ | 1.08262668×10⁻³ |
| Equatorial radius | 6378.137 km |
| SGP4 orbital period | 227965.985891807824 s (≈ 2.6385 d) |
| Performance horizon | 6 SGP4 periods |

### Ground stations

| Station | Latitude (°) | Longitude (°) | Altitude (km) |
|---|---:|---:|---:|
| Kourou | 5.25144 | −52.80466 | −0.01467 |
| Troll | −72.011977 | 2.536103 | 1.298 |

## Visibility windows (Keplerian prediction)

Visibility is defined as elevation ≥ 0° relative to the local horizon, using
propagation of the initial Keplerian estimate without J₂.

| Station | Start (UTC) | End (UTC) |
|---|---|---|
| Kourou | 2025-10-27T18:43:57.769 | 2025-10-28T07:30:57.769 |
| Troll | 2025-10-27T08:00:57.769 | 2025-10-27T09:09:57.769 |

## Simulated measurements

Truth azimuth, elevation and range are generated from Aerospace Toolbox SGP4
using the INTEGRAL TLE. Independent Gaussian noise is added; samples that fall
below the horizon after noise are rejected.

| Station | Accepted samples |
|---|---:|
| Kourou | 767 |
| Troll | 69 |
| **Total** | **836** |

## SGP4 truth state at the estimation epoch

Cartesian inertial state (km, km/s) at 2025-10-27T07:10:57.769 UTC:

| Component | Value |
|---|---:|
| \(r_x\) | −27352.712753275140 km |
| \(r_y\) | 560.400678713032 km |
| \(r_z\) | 12267.068960966921 km |
| \(v_x\) | 1.985231868975 km/s |
| \(v_y\) | 0.023832474808 km/s |
| \(v_z\) | −4.207840549951 km/s |

## Case definitions

| Case | Description | J₂ | Range | Stations |
|---:|---|---|---|---|
| I | Troll angles | off | off | Troll |
| II | Troll angles with J₂ | on | off | Troll |
| III | Troll angles and range | off | on | Troll |
| IV | Troll angles and range with J₂ | on | on | Troll |
| V | Both stations angles and range | off | on | Kourou + Troll |
| VI | Both stations angles and range with J₂ | on | on | Kourou + Troll |

## Estimated states at the estimation epoch

| Case | \(r_x\) (km) | \(r_y\) (km) | \(r_z\) (km) | \(v_x\) (km/s) | \(v_y\) (km/s) | \(v_z\) (km/s) |
|---:|---:|---:|---:|---:|---:|---:|
| I | −27367.850667375871 | 576.959404433231 | 12258.864657050759 | 1.991183298353 | 0.021821716568 | −4.208339363151 |
| II | −27360.311644922142 | 576.962659337678 | 12258.114456280440 | 1.989134346232 | 0.021857612240 | −4.208006347615 |
| III | −27367.229871589774 | 456.968859719057 | 12248.494178919040 | 1.990612719741 | 0.028365523755 | −4.207308289374 |
| IV | −27374.322817505625 | 438.930015099681 | 12237.509115665212 | 1.992335861786 | 0.026953762021 | −4.206319942383 |
| V | −27388.259605971572 | 137.001885949534 | 12200.533708479783 | 1.995519785932 | 0.066996813790 | −4.202419704933 |
| VI | −27395.964558294796 | 124.354438844690 | 12188.319393682252 | 1.997454935671 | 0.068419148416 | −4.201299269558 |

## Formal navigation metrics

Formal uncertainties come from the SVD of the whitened measurement Jacobian.
\(\sqrt{\mathrm{tr}\,P_{rr}}\) and \(\sqrt{\mathrm{tr}\,P_{vv}}\) are compact
position and velocity uncertainty summaries. The semimajor-axis standard
deviation uses the analytical vis-viva gradient. Weighted residual RMS and
reduced \(\chi^2\) are computed from the whitened residual vector. Exit flags
are those returned by `lsqnonlin` (positive values indicate convergence).

| Case | \(\sqrt{\mathrm{tr}\,P_{rr}}\) (km) | \(\sqrt{\mathrm{tr}\,P_{vv}}\) (km/s) | \(\sigma_a\) (km) | Weighted RMS | Reduced \(\chi^2\) | Jacobian condition | Exit flag |
|---:|---:|---:|---:|---:|---:|---:|---:|
| I | 89.706784239 | 0.0233236979725 | 2931.00638028 | 0.982689536905 | 1.00957321348 | 1.07493942478×10⁶ | 3 |
| II | 89.7055793345 | 0.0233270681057 | 2909.72850626 | 0.983148441228 | 1.01051635101 | 1.07517288305×10⁶ | 3 |
| III | 7.55629163706 | 0.000876720793887 | 9.00264632249 | 3.82149998822 | 15.0397983438 | 3.11164488301×10⁷ | 3 |
| IV | 7.57202559657 | 0.000878992079192 | 9.00351799998 | 5.2050208983 | 27.90096621 | 3.11789540001×10⁷ | 3 |
| V | 0.129332586363 | 1.45179527239×10⁻⁵ | 0.00528970299483 | 12.7996637493 | 164.224273131 | 3.7112489254×10⁷ | 4 |
| VI | 0.12939200287 | 1.45291245356×10⁻⁵ | 0.00528422951349 | 13.8781838109 | 193.065865951 | 3.71283425413×10⁷ | 4 |

### Metric interpretation (summary)

- **Angles-only Troll (I–II):** formal position uncertainty is large (~90 km)
  and \(\sigma_a\) is thousands of kilometres; reduced \(\chi^2 \approx 1\)
  indicates that the noise model is statistically consistent with the fit.
- **Adding range at Troll (III–IV):** formal position uncertainty drops by an
  order of magnitude and \(\sigma_a\) collapses to ~9 km, but reduced \(\chi^2\)
  rises above 15 — a signature of dynamics/measurement-model mismatch relative
  to SGP4 truth when range tightly constrains the geometry.
- **Both stations with range (V–VI):** formal uncertainties become sub-kilometre
  in position and millimetre-scale in \(\sigma_a\), while reduced \(\chi^2\)
  grows further (~164–193). The information content is high, but the simple
  two-body/J₂ force model cannot absorb all differences versus SGP4 over the
  long, eccentric INTEGRAL arc.

## Six-orbit prediction errors versus SGP4

Each estimated state is propagated with the same force model used in that
case (two-body or two-body + J₂) for six SGP4 periods and compared with the
SGP4 trajectory at 60 s steps.

| Case | Max \(\|\Delta\mathbf{r}\|\) (km) | Final \(\|\Delta\mathbf{r}\|\) (km) | RMS \(\|\Delta\mathbf{r}\|\) (km) | Max \(\|\Delta\mathbf{v}\|\) (km/s) | Final \(\|\Delta\mathbf{v}\|\) (km/s) | RMS \(\|\Delta\mathbf{v}\|\) (km/s) |
|---:|---:|---:|---:|---:|---:|---:|
| I | 64237.41394095 | 54718.95511316 | 18357.02519988 | 8.79378308 | 2.95000453 | 1.74984622 |
| II | 44925.53185637 | 34883.54841762 | 10764.00088285 | 8.79009693 | 2.27410380 | 1.29923431 |
| III | 46094.38189099 | 35994.36609862 | 11113.99589031 | 8.78171923 | 2.31460571 | 1.32865467 |
| IV | 45684.61937462 | 35634.51696857 | 11020.05598998 | 8.78825400 | 2.30331789 | 1.31902223 |
| V | 6626.30522339 | 4356.10650703 | 1404.24895786 | 2.55496106 | 0.422775957 | 0.193293977 |
| VI | 6549.47540206 | 4334.09968235 | 1366.49375555 | 2.53398368 | 0.423488170 | 0.192043408 |

Cases V and VI reduce RMS position error by roughly an order of magnitude
relative to the Troll-only solutions, confirming the geometric value of the
long Kourou pass. Residual multi-thousand-kilometre growth over six periods
is expected for a highly eccentric HEO when the estimator dynamics (two-body
± J₂) differ from the SGP4 truth model.

## Verification

All automated checks in the main script passed:

- every batch solve returned a positive `lsqnonlin` exit flag;
- each formal covariance is symmetric and positive semidefinite (to numerical
  tolerance);
- each whitened Jacobian has numerical rank 6;
- the analytical semimajor-axis gradient matches central finite differences;
- all six-orbit position and velocity errors are finite.

**Final message:** Batch orbit-determination verification passed with the INTEGRAL TLE.

## Generated figures

| File | Content |
|---|---|
| [`plots/visibility_profiles.png`](plots/visibility_profiles.png) | Full-arc predicted azimuth and elevation |
| [`plots/visibility_window_profiles.png`](plots/visibility_window_profiles.png) | Zoomed visible passes |
| [`plots/measurement_noise_residuals.png`](plots/measurement_noise_residuals.png) | Simulated measurement residuals vs ±3σ |
| [`plots/individual_trajectory_errors.png`](plots/individual_trajectory_errors.png) | Per-case six-orbit error time histories |
| [`plots/combined_trajectory_errors.png`](plots/combined_trajectory_errors.png) | Overlay of all six cases |
