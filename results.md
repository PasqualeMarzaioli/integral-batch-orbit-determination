# Results — INTEGRAL Batch Orbit Determination

**Author:** Pasquale Marzaioli

This file records the deterministic reference output from
`integral_batch_orbit_determination.m` with random seed 42. Distances are in
kilometres, time in seconds, velocity in kilometres per second, and angles in
degrees unless stated otherwise. MATLAB R2025b Update 5 was used.

## Run configuration

| Quantity | Value |
|---|---|
| Spacecraft | INTEGRAL (NORAD 27540) |
| TLE epoch | 2025-10-25T04:33:33.202 UTC |
| Initial Keplerian epoch | 2025-10-26T01:10:57.769 UTC |
| Estimation epoch | 2025-10-27T07:10:57.769 UTC |
| Final observation epoch | 2025-10-28T09:59:57.769 UTC |
| Observation cadence | 60 s |
| Random seed | 42 (`twister`) |
| Angular noise, 1 sigma | 0.125 deg at both stations |
| Range noise, 1 sigma | 0.01 km at both stations |
| Earth gravitational parameter | 398600.4418 km^3/s^2 |
| Earth J2 | 1.08262668e-3 |
| Equatorial radius | 6378.137 km |
| TAI-UTC | 37 s |
| Earth orientation | Measured IERS finals2000A, MJD 60975-60977 |
| SGP4 period | 227965.985891807824 s |
| Performance samples | 22798 |
| Performance cadence | 59.998943516727941 s |
| Performance endpoint | Exactly 6 periods, 2025-11-12T03:07:33.684 UTC |

### Ground stations

| Station | Latitude | Longitude | Altitude |
|---|---:|---:|---:|
| Kourou | 5.25144 deg | -52.80466 deg | -0.01467 km |
| Troll | -72.011977 deg | 2.536103 deg | 1.298 km |

## Observation geometry

The no-J2 Keplerian planning mask gives:

| Station | Start (UTC) | End (UTC) |
|---|---|---|
| Kourou | 2025-10-27T18:43:57.769 | 2025-10-28T07:30:57.769 |
| Troll | 2025-10-27T08:00:57.769 | 2025-10-27T09:09:57.769 |

The planning and SGP4-reference masks differ by one sample at each station.
Measurements are generated from the reference mask, then rejected if noisy
elevation is below the horizon.

| Station | Accepted samples |
|---|---:|
| Kourou | 766 |
| Troll | 69 |
| **Total** | **835** |

## SGP4 synthetic-reference state

GCRF Cartesian state at 2025-10-27T07:10:57.769 UTC:

| Component | Value |
|---|---:|
| rx | -27352.712753275140 km |
| ry | 560.400678713032 km |
| rz | 12267.068960966921 km |
| vx | 1.985231868975 km/s |
| vy | 0.023832474808 km/s |
| vz | -4.207840549951 km/s |

The estimator is not initialized from this state. It starts from the initial
Keplerian estimate propagated independently to the estimation epoch; that
initial guess is about 157.405 km and 0.014537 km/s from the reference.

## Case definitions

| Case | Description | J2 | Range | Stations |
|---:|---|---|---|---|
| I | Troll angles | off | off | Troll |
| II | Troll angles with J2 | on | off | Troll |
| III | Troll angles and range | off | on | Troll |
| IV | Troll angles and range with J2 | on | on | Troll |
| V | Both stations, angles and range | off | on | Kourou + Troll |
| VI | Both stations, angles and range with J2 | on | on | Kourou + Troll |

## Estimated states at the estimation epoch

| Case | rx | ry | rz | vx | vy | vz |
|---:|---:|---:|---:|---:|---:|---:|
| I | -27348.1244756334 | 576.733040184762 | 12258.4308538559 | 1.98600385502157 | 0.0221419594295647 | -4.20800888535507 |
| II | -27340.5933392621 | 576.737300611700 | 12257.6815222825 | 1.98395618406591 | 0.0221777243051154 | -4.20767579509755 |
| III | -27367.0446804894 | 452.050081469402 | 12248.5250459982 | 1.99054998329226 | 0.0289136585390942 | -4.20731310447858 |
| IV | -27374.1231148893 | 434.154488202428 | 12237.5592492865 | 1.99227051863446 | 0.0274771835017009 | -4.20632684900093 |
| V | -27388.3044845833 | 136.450977857329 | 12200.4560488424 | 1.99553111206602 | 0.0670583109589392 | -4.20241244992742 |
| VI | -27396.0190421911 | 123.675674070215 | 12188.2247092603 | 1.99746873437737 | 0.0684950163816909 | -4.20129036523041 |

## Formal navigation metrics

The covariance is the inverse normal matrix of the whitened local Jacobian;
it is conditional on the simplified force model and independent Gaussian
measurement noise. It is not scaled to hide model mismatch.

| Case | Sqrt trace Prr | Sqrt trace Pvv | Semimajor-axis sigma | Weighted RMS | Reduced chi-square | Jacobian condition | Exit |
|---:|---:|---:|---:|---:|---:|---:|---:|
| I | 89.6801061300101 | 0.0233245627495551 | 2881.84080221683 | 1.00244047381210 | 1.05056358097011 | 1.07649580834095e6 | 3 |
| II | 89.6788825250752 | 0.0233279271068827 | 2861.10988720458 | 1.00309844321055 | 1.05194314526103 | 1.07672918346548e6 | 3 |
| III | 7.55608718750481 | 0.000876686630480722 | 9.00084345161418 | 3.93675599126431 | 15.9606760253451 | 3.11157023845165e7 | 3 |
| IV | 7.57185797401532 | 0.000878965606282135 | 9.00166978840512 | 5.29986548746127 | 28.9270390862333 | 3.11783572255384e7 | 3 |
| V | 0.129979469762742 | 1.45918626155842e-5 | 0.00532135732900469 | 12.7842495565482 | 163.829442574580 | 3.72341692430411e7 | 4 |
| VI | 0.130042435533348 | 1.46034257415675e-5 | 0.00531985961359901 | 13.8472569069196 | 192.206899653787 | 3.72510081018873e7 | 4 |

The semimajor-axis sigmas in cases V and VI are approximately 5.32 m.

## Synthetic-reference consistency at the estimation epoch

The state Mahalanobis distance is

```math
d_M=\sqrt{(\hat{\mathbf x}-\mathbf x_{ref})^T
P^{-1}(\hat{\mathbf x}-\mathbf x_{ref})}.
```

| Case | Position error | Velocity error | Semimajor-axis error | Position error / formal sigma | State Mahalanobis distance |
|---:|---:|---:|---:|---:|---:|
| I | 19.0372061348789 | 0.00186604970758319 | 35.3768781845865 | 0.212279032177778 | 24.7758910127651 |
| II | 22.4028885667439 | 0.00209588057297581 | 316.606877226426 | 0.249812307378828 | 24.0367106021121 |
| III | 110.856361310901 | 0.00737420956621104 | 331.569468322064 | 14.6711331619120 | 7465.16081858731 |
| IV | 131.405202660883 | 0.00806955891349314 | 331.532850852265 | 17.3544198942759 | 7134.43315099144 |
| V | 430.624430629362 | 0.0447661880109381 | 6.25657721234893 | 3313.01882839960 | 175390.932655489 |
| VI | 445.893014485671 | 0.0467695244207160 | 1.50141673136386 | 3428.82700294649 | 198084.296267390 |

The large normalized distances demonstrate that the formal covariance does not
represent total state error when the measurement generator and estimator use
different dynamics. Reduced chi-square near one for cases I-II describes the
angles residuals, not full-state consistency.

## Exact six-period prediction against SGP4

Each estimate is propagated with its fitting force model and evaluated on a
grid that includes the exact six-period endpoint.

| Case | Max position | Final position | RMS position | Max velocity | Final velocity | RMS velocity |
|---:|---:|---:|---:|---:|---:|---:|
| I | 1639.04095227385 | 960.834288119004 | 626.120848592346 | 0.626015923772869 | 0.0973397879789071 | 0.0480999868308349 |
| II | 42088.6361295355 | 42088.6361295355 | 8866.67339974651 | 8.77720356454543 | 8.77720356454543 | 1.16687073849095 |
| III | 45619.7949526142 | 35582.5732831055 | 10942.1096870816 | 8.78120381421653 | 2.30948315864906 | 1.31601289468566 |
| IV | 45211.9227108687 | 35224.4664492586 | 10849.4346521662 | 8.78779647130704 | 2.29812917881034 | 1.30635056233410 |
| V | 6622.21800165598 | 4365.86162518606 | 1404.41802461185 | 2.55330088792512 | 0.426402928487177 | 0.193190880316429 |
| VI | 6544.28175107971 | 4342.91821097810 | 1366.60664645844 | 2.53205453029653 | 0.427041574049512 | 0.191911570659021 |

## Model-only control

This control starts each simplified force model at the exact SGP4-reference
state, eliminating estimation error at the initial epoch.

| Force model | Max position | Final position | RMS position | Max velocity | Final velocity | RMS velocity |
|---|---:|---:|---:|---:|---:|---:|
| Two-body | 7705.35943394438 | 5061.39591536256 | 1339.96513479953 | 2.95564612499376 | 0.491552735129402 | 0.224896604432063 |
| Two-body + J2 | 6837.59281731431 | 4505.31101639342 | 1190.41201678332 | 2.64460209318579 | 0.444567400740537 | 0.200797381104172 |

The control confirms that force-model difference alone creates roughly
1.2e3-1.3e3 km RMS position error over the six-period horizon.

## Verification results

The complete run passed all in-script assertions:

- TLE structure and checksums are valid;
- observation and performance endpoint grids align exactly;
- both stations contribute measurements and every retained reference sample
  has nonnegative true elevation;
- deterministic counts are Kourou 766 and Troll 69;
- all six solves return positive exit flags;
- all whitened Jacobians have numerical rank 6;
- all covariance matrices are symmetric and positive semidefinite within the
  stated numerical tolerances;
- the analytical semimajor-axis gradient passes central finite differences;
- all fitted and model-only six-period errors are finite.

Additional audit checks produced:

| Check | Result |
|---|---:|
| Custom AER vs toolbox, max range difference | 0.018 m |
| Custom AER vs toolbox, max angular difference | 1.5e-6 deg |
| J2 acceleration vs potential gradient, relative error | 5.7e-9 |
| Six-period invariant drift, maximum relative | 8.1e-10 |
| Covariance perturbation-scale sensitivity, maximum relative | 5.3e-5 |
| Ignoring EOP, Kourou visible range RMS change | 15.2 m |

Final program message:

> Batch orbit-determination verification passed with the INTEGRAL TLE reference.

## Generated figures

| File | Content |
|---|---|
| [`plots/visibility_profiles.png`](plots/visibility_profiles.png) | Full-arc Keplerian planning geometry |
| [`plots/visibility_window_profiles.png`](plots/visibility_window_profiles.png) | Planning visibility close views |
| [`plots/measurement_noise_residuals.png`](plots/measurement_noise_residuals.png) | Accepted measurement noise and three-sigma bounds |
| [`plots/individual_trajectory_errors.png`](plots/individual_trajectory_errors.png) | Per-case six-period reference errors |
| [`plots/combined_trajectory_errors.png`](plots/combined_trajectory_errors.png) | Combined six-case comparison |
