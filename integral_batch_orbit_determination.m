% integral_batch_orbit_determination.m — Track INTEGRAL and solve batch orbit determination.
% The script builds visibility, simulates SGP4-reference measurements, fits six states, and assesses them.
% Author: Pasquale Marzaioli

clear;
close all;
clc;

%% Configuration and physical constants

muEarth = 398600.4418;       % km^3/s^2
earthJ2 = 1.08262668e-3;
earthEquatorialRadius = 6378.137; % km
earthEllipsoid = wgs84Ellipsoid("kilometer");

initialEstimateEpoch = datetime(2025, 10, 26, 1, 10, 57, 769, ...
    "TimeZone", "UTC", "Format", "yyyy-MM-dd'T'HH:mm:ss.SSS");
estimationEpoch = datetime(2025, 10, 27, 7, 10, 57, 769, ...
    "TimeZone", "UTC", "Format", "yyyy-MM-dd'T'HH:mm:ss.SSS");
finalObservationEpoch = datetime(2025, 10, 28, 9, 59, 57, 769, ...
    "TimeZone", "UTC", "Format", "yyyy-MM-dd'T'HH:mm:ss.SSS");
measurementStep = 60; % s

initialEstimate = [7896.37847595; -3152.23575783; 149961.25963557; ...
                  -0.6035374932; 0.0159618300; 0.0321154658];

stations = table([5.25144; -72.011977], [-52.80466; 2.536103], ...
    [-0.01467; 1.298], [0.125; 0.125], [0.01; 0.01], ...
    'VariableNames', {'LatitudeDeg', 'LongitudeDeg', 'AltitudeKm', ...
    'AngularSigmaDeg', 'RangeSigmaKm'}, ...
    'RowNames', {'Kourou', 'Troll'});

% Use the INTEGRAL TLE for the analysis epoch.
tleLine1 = '1 27540U 02048A   25298.18996762  .00000023  00000-0  00000-0 0  9991';
tleLine2 = '2 27540  91.0900 358.3898 8628526 267.2169  62.6507  0.37900391 25750';
validateTle(tleLine1, tleLine2);

randomSeed = 42;
saveFigures = true;
figureDirectory = "plots";
integrationOptions = odeset("RelTol", 1e-11, "AbsTol", 1e-12);

%% Keplerian visibility from Kourou and Troll

observationEpochs = (estimationEpoch:seconds(measurementStep):finalObservationEpoch).';
assert(observationEpochs(end) == finalObservationEpoch, ...
    "The configured final observation epoch is not aligned with the sample grid.");
observationOffsets = seconds(observationEpochs - initialEstimateEpoch);
observationRotations = inertialToEarthFixedRotations(observationEpochs);
rotationOrthogonalityError = pagemtimes(observationRotations, ...
    permute(observationRotations, [2, 1, 3])) - eye(3);
assert(max(abs(rotationOrthogonalityError), [], "all") < 1e-12, ...
    "An inertial-to-Earth-fixed rotation is not orthogonal.");
keplerianObservationStates = propagateFromEpoch(initialEstimate, ...
    observationOffsets, muEarth, earthJ2, earthEquatorialRadius, false, integrationOptions);

predictedAer = zeros(numel(observationEpochs), 3, height(stations));
plannedVisibility = false(numel(observationEpochs), height(stations));
for stationIndex = 1:height(stations)
    predictedAer(:, :, stationIndex) = statesToAer(keplerianObservationStates, ...
        observationRotations, stations(stationIndex, :), earthEllipsoid);
    plannedVisibility(:, stationIndex) = predictedAer(:, 2, stationIndex) >= 0;
end

visibilityWindows = table();
for stationIndex = 1:height(stations)
    stationWindows = logicalWindows(observationEpochs, plannedVisibility(:, stationIndex));
    stationWindows.Station = repmat(string(stations.Properties.RowNames{stationIndex}), ...
        height(stationWindows), 1);
    visibilityWindows = [visibilityWindows; stationWindows]; %#ok<AGROW>
end
visibilityWindows = movevars(visibilityWindows, "Station", "Before", 1);
fprintf("Visibility windows from the initial Keplerian state:\n");
disp(visibilityWindows);

plotVisibilityProfiles(observationEpochs, predictedAer, plannedVisibility, stations, ...
    "Predicted azimuth and elevation", "visibility_profiles", ...
    saveFigures, figureDirectory);
plotVisibilityZooms(observationEpochs, predictedAer, plannedVisibility, stations, ...
    "Visibility-window azimuth and elevation", "visibility_window_profiles", ...
    saveFigures, figureDirectory);

%% SGP4 synthetic reference and noisy measurements

tleArtifact = writeTemporaryTle(tleLine1, tleLine2);
tleFile = tleArtifact.File;
truthScenario = satelliteScenario(estimationEpoch, finalObservationEpoch, measurementStep);
truthSatellite = satellite(truthScenario, tleFile, OrbitPropagator="sgp4", Name="INTEGRAL");
[truthPosition, truthVelocity, truthEpochs] = states(truthSatellite, ...
    CoordinateFrame="inertial");
truthStates = [squeeze(truthPosition); squeeze(truthVelocity)] / 1000;
truthEpochs = truthEpochs(:);

[epochsFound, truthIndices] = ismember(observationEpochs, truthEpochs);
assert(all(epochsFound), "At least one visibility-grid epoch is absent from the SGP4 grid.");
truthStates = truthStates(:, truthIndices);
truthEpochs = truthEpochs(truthIndices);
assert(max(abs(seconds(truthEpochs - observationEpochs))) < 1e-6, ...
    "SGP4 and visibility epoch grids are misaligned after timestamp matching.");

truthAer = zeros(numel(observationEpochs), 3, height(stations));
referenceVisibility = false(numel(observationEpochs), height(stations));
for stationIndex = 1:height(stations)
    truthAer(:, :, stationIndex) = statesToAer(truthStates, observationRotations, ...
        stations(stationIndex, :), earthEllipsoid);
    referenceVisibility(:, stationIndex) = truthAer(:, 2, stationIndex) >= 0;
end
visibilityMismatchCounts = sum(plannedVisibility ~= referenceVisibility, 1);
fprintf("Planning/reference visibility mismatches: Kourou %d, Troll %d samples.\n", ...
    visibilityMismatchCounts);

rng(randomSeed, "twister");
measurements = simulateMeasurements(observationEpochs, truthAer, referenceVisibility, stations);
measurementCounts = [sum(measurements.Station == "Kourou"), ...
    sum(measurements.Station == "Troll")];
assert(all(measurementCounts > 0), "Each station must contribute measurements.");
assert(isequal(measurementCounts, [766, 69]), ...
    "The deterministic measurement-count regression changed.");
assert(all(measurements.TruthElDeg >= 0), ...
    "A simulated measurement was generated from a sub-horizon reference sample.");
fprintf("Accepted simulated measurements: Kourou %d, Troll %d.\n", ...
    measurementCounts);
plotMeasurementResiduals(measurements, stations, "Measurement pass-through residuals", ...
    "measurement_noise_residuals", saveFigures, figureDirectory);

%% Six independent weighted nonlinear batch solutions

% Keep the estimator independent from the synthetic SGP4 reference by using
% the propagated Keplerian estimate at the estimation epoch.
navigationInitialGuess = keplerianObservationStates(:, 1);
caseDefinitions = table((1:6).', ...
    ["Troll angles"; "Troll angles with J2"; "Troll angles and range"; ...
     "Troll angles and range with J2"; "Both stations angles and range"; ...
     "Both stations angles and range with J2"], ...
    [false; true; false; true; false; true], ...
    [false; false; true; true; true; true], ...
    [false; false; false; false; true; true], ...
    'VariableNames', {'Case', 'Description', 'UseJ2', 'UseRange', 'UseBothStations'});

solutions = repmat(emptySolution(), height(caseDefinitions), 1);
for caseIndex = 1:height(caseDefinitions)
    fprintf("Solving batch case %d: %s\n", caseIndex, caseDefinitions.Description(caseIndex));
    if caseDefinitions.UseBothStations(caseIndex)
        stationSelection = true(height(measurements), 1);
    else
        stationSelection = measurements.Station == "Troll";
    end
    solutions(caseIndex) = solveNavigationCase(measurements(stationSelection, :), ...
        caseDefinitions.UseRange(caseIndex), caseDefinitions.UseJ2(caseIndex), ...
        navigationInitialGuess, estimationEpoch, stations, muEarth, earthJ2, ...
        earthEquatorialRadius, earthEllipsoid, observationRotations, integrationOptions);
end

stateEstimates = cat(2, solutions.State).';
solutionTable = array2table(stateEstimates, 'VariableNames', ...
    {'rx_km', 'ry_km', 'rz_km', 'vx_km_s', 'vy_km_s', 'vz_km_s'});
solutionTable = addvars(solutionTable, caseDefinitions.Case, caseDefinitions.Description, ...
    'Before', 1, 'NewVariableNames', {'Case', 'Description'});
disp(solutionTable);

metricTable = table(caseDefinitions.Case, [solutions.PositionTraceSigma].', ...
    [solutions.VelocityTraceSigma].', [solutions.SemimajorAxisSigma].', ...
    [solutions.WeightedResidualRms].', [solutions.ReducedChiSquare].', ...
    [solutions.JacobianCondition].', [solutions.ExitFlag].', ...
    'VariableNames', {'Case', 'SqrtTracePositionKm', 'SqrtTraceVelocityKmS', ...
    'SemimajorAxisSigmaKm', 'WeightedResidualRms', 'ReducedChiSquare', ...
    'JacobianCondition', 'ExitFlag'});
disp(metricTable);

% Compare formal noise-only covariance with the known synthetic-reference
% error; large normalized distances expose force-model bias directly.
stateErrorsAtEpoch = stateEstimates - truthStates(:, 1).';
positionErrorsAtEpoch = vecnorm(stateErrorsAtEpoch(:, 1:3), 2, 2);
velocityErrorsAtEpoch = vecnorm(stateErrorsAtEpoch(:, 4:6), 2, 2);
semimajorAxisErrorsAtEpoch = zeros(6, 1);
stateMahalanobisDistances = zeros(6, 1);
for caseIndex = 1:6
    semimajorAxisErrorsAtEpoch(caseIndex) = abs( ...
        semimajorAxis(stateEstimates(caseIndex, :).', muEarth) ...
        - semimajorAxis(truthStates(:, 1), muEarth));
    stateMahalanobisDistances(caseIndex) = sqrt(max(0, ...
        stateErrorsAtEpoch(caseIndex, :) ...
        * (solutions(caseIndex).Covariance \ stateErrorsAtEpoch(caseIndex, :).')));
end
truthConsistencyTable = table(caseDefinitions.Case, positionErrorsAtEpoch, ...
    velocityErrorsAtEpoch, semimajorAxisErrorsAtEpoch, ...
    positionErrorsAtEpoch ./ [solutions.PositionTraceSigma].', ...
    stateMahalanobisDistances, ...
    'VariableNames', {'Case', 'PositionErrorKm', 'VelocityErrorKmS', ...
    'SemimajorAxisErrorKm', 'PositionErrorToFormalSigma', ...
    'StateMahalanobisDistance'});
disp(truthConsistencyTable);

%% Six-orbit performance against SGP4

meanMotionRevolutionsPerDay = str2double(tleLine2(53:63));
sgp4Period = 86400 / meanMotionRevolutionsPerDay;
performanceSampleCount = round(6 * sgp4Period / measurementStep);
performanceOffsets = linspace(0, 6 * sgp4Period, performanceSampleCount + 1).';
performanceEpochs = estimationEpoch + seconds(performanceOffsets);
performanceStep = performanceOffsets(2);
assert(abs(performanceOffsets(end) / sgp4Period - 6) < 10 * eps(6), ...
    "The requested performance grid does not end at exactly six periods.");

performanceScenario = satelliteScenario(estimationEpoch, performanceEpochs(end), performanceStep);
performanceSatellite = satellite(performanceScenario, tleFile, ...
    OrbitPropagator="sgp4", Name="INTEGRAL");
[performancePosition, performanceVelocity, performanceTruthEpochs] = states( ...
    performanceSatellite, CoordinateFrame="inertial");
performanceTruth = [squeeze(performancePosition); squeeze(performanceVelocity)] / 1000;
performanceTruthEpochs = performanceTruthEpochs(:);

assert(numel(performanceTruthEpochs) == numel(performanceEpochs), ...
    "The SGP4 performance grid has an unexpected sample count.");
assert(max(abs(seconds(performanceTruthEpochs - performanceEpochs))) < 1e-6, ...
    "SGP4 and requested performance grids are not aligned.");

positionErrors = zeros(numel(performanceEpochs), 6);
velocityErrors = zeros(numel(performanceEpochs), 6);
for caseIndex = 1:6
    estimatedHistory = propagateFromEpoch(solutions(caseIndex).State, ...
        performanceOffsets, muEarth, earthJ2, earthEquatorialRadius, ...
        caseDefinitions.UseJ2(caseIndex), integrationOptions);
    positionErrors(:, caseIndex) = vecnorm( ...
        estimatedHistory(1:3, :) - performanceTruth(1:3, :), 2, 1).';
    velocityErrors(:, caseIndex) = vecnorm( ...
        estimatedHistory(4:6, :) - performanceTruth(4:6, :), 2, 1).';
end

performanceMetricTable = table(caseDefinitions.Case, max(positionErrors).', ...
    positionErrors(end, :).', sqrt(mean(positionErrors.^2)).', ...
    max(velocityErrors).', velocityErrors(end, :).', ...
    sqrt(mean(velocityErrors.^2)).', ...
    'VariableNames', {'Case', 'MaxPositionErrorKm', 'FinalPositionErrorKm', ...
    'RmsPositionErrorKm', 'MaxVelocityErrorKmS', 'FinalVelocityErrorKmS', ...
    'RmsVelocityErrorKmS'});
disp(performanceMetricTable);

% Starting each simplified force model at the exact reference state isolates
% free-flight model error from the preceding estimation error.
modelOnlyPositionErrors = zeros(numel(performanceEpochs), 2);
modelOnlyVelocityErrors = zeros(numel(performanceEpochs), 2);
for forceModelIndex = 1:2
    modelOnlyHistory = propagateFromEpoch(truthStates(:, 1), performanceOffsets, ...
        muEarth, earthJ2, earthEquatorialRadius, forceModelIndex == 2, integrationOptions);
    modelOnlyPositionErrors(:, forceModelIndex) = vecnorm( ...
        modelOnlyHistory(1:3, :) - performanceTruth(1:3, :), 2, 1).';
    modelOnlyVelocityErrors(:, forceModelIndex) = vecnorm( ...
        modelOnlyHistory(4:6, :) - performanceTruth(4:6, :), 2, 1).';
end
modelOnlyMetricTable = table(["Two-body"; "Two-body + J2"], ...
    max(modelOnlyPositionErrors).', modelOnlyPositionErrors(end, :).', ...
    sqrt(mean(modelOnlyPositionErrors.^2)).', max(modelOnlyVelocityErrors).', ...
    modelOnlyVelocityErrors(end, :).', sqrt(mean(modelOnlyVelocityErrors.^2)).', ...
    'VariableNames', {'ForceModel', 'MaxPositionErrorKm', 'FinalPositionErrorKm', ...
    'RmsPositionErrorKm', 'MaxVelocityErrorKmS', 'FinalVelocityErrorKmS', ...
    'RmsVelocityErrorKmS'});
disp(modelOnlyMetricTable);

normalizedTime = performanceOffsets / sgp4Period;
plotIndividualTrajectoryErrors(normalizedTime, positionErrors, velocityErrors, ...
    "Individual navigation trajectory errors", "individual_trajectory_errors", ...
    saveFigures, figureDirectory);
plotCombinedTrajectoryErrors(normalizedTime, positionErrors, velocityErrors, ...
    "Combined navigation trajectory errors", "combined_trajectory_errors", ...
    saveFigures, figureDirectory);

%% Numerical and physical verification

assert(all([solutions.ExitFlag] > 0), "At least one batch solution did not converge.");
for caseIndex = 1:6
    covariance = solutions(caseIndex).Covariance;
    symmetryScale = max(1, norm(covariance, "fro"));
    assert(norm(covariance - covariance.', "fro") < 1e-10 * symmetryScale, ...
        "Case %d covariance is not symmetric.", caseIndex);
    assert(min(eig((covariance + covariance.') / 2)) > -1e-10 * symmetryScale, ...
        "Case %d covariance is not positive semidefinite.", caseIndex);
    assertSemimajorAxisGradient(solutions(caseIndex).State, muEarth);
end
assert(all(isfinite(positionErrors), "all") && all(isfinite(velocityErrors), "all") ...
    && all(isfinite(modelOnlyPositionErrors), "all") ...
    && all(isfinite(modelOnlyVelocityErrors), "all"), ...
    "Non-finite values occurred in the six-orbit comparison.");
clear tleArtifact;
fprintf("Batch orbit-determination verification passed with the INTEGRAL TLE reference.\n");

%% Local functions

function derivative = orbitalDynamics(~, state, mu, j2, equatorialRadius, useJ2)
% Evaluate two-body acceleration with the optional first zonal harmonic correction.
position = state(1:3);
radius = norm(position);
acceleration = -mu * position / radius^3;
if useJ2
    zRatioSquared = (position(3) / radius)^2;
    factor = 1.5 * j2 * mu * equatorialRadius^2 / radius^5;
    acceleration = acceleration + factor * [ ...
        position(1) * (5 * zRatioSquared - 1); ...
        position(2) * (5 * zRatioSquared - 1); ...
        position(3) * (5 * zRatioSquared - 3)];
end
derivative = [state(4:6); acceleration];
end

function history = propagateFromEpoch(initialState, offsets, mu, j2, radius, useJ2, options)
% Propagate once to a monotonic set of offsets, preserving duplicate-free epochs.
offsets = offsets(:);
if offsets(1) == 0
    requestedTimes = offsets;
    removeInitial = false;
else
    requestedTimes = [0; offsets];
    removeInitial = true;
end
[~, integrated] = ode113(@(time, state) orbitalDynamics( ...
    time, state, mu, j2, radius, useJ2), requestedTimes, initialState, options);
if removeInitial
    integrated = integrated(2:end, :);
end
history = integrated.';
end

function rotations = inertialToEarthFixedRotations(epochs)
% Build reproducible GCRF-to-ITRF rotations from measured IERS daily records.
% Values are from finals2000A, retrieved 2026-07-15, and linearly interpolated.
dailyMjd = (60975:60977).';
dailyDeltaUt1 = [0.0940583; 0.0943517; 0.0944648]; % UT1 - UTC, s
dailyPolarMotion = [ ...
    8.94243682943350e-7, 1.56317990386467e-6; ...
    8.88401678085980e-7, 1.56104672366778e-6; ...
    8.82768143111488e-7, 1.55980560064414e-6]; % rad
dailyCipCorrection = [ ...
    2.00228050298238e-9, 2.08469882877100e-10; ...
    2.01197677660457e-9, 1.69684788388338e-10; ...
    2.00712863979348e-9, 1.26051557088479e-10]; % rad
epochMjd = mjuliandate(epochs);
assert(all(epochMjd >= dailyMjd(1) & epochMjd <= dailyMjd(end)), ...
    "The pinned Earth-orientation records do not cover every observation epoch.");
deltaUt1 = interp1(dailyMjd, dailyDeltaUt1, epochMjd, "linear");
polarMotionRadians = interp1(dailyMjd, dailyPolarMotion, epochMjd, "linear");
cipCorrectionRadians = interp1(dailyMjd, dailyCipCorrection, epochMjd, "linear");
taiMinusUtc = 37 * ones(size(epochMjd)); % Valid throughout the fixed 2025 arc.
rotations = dcmeci2ecef("IAU-2000/2006", epochs, taiMinusUtc, deltaUt1, ...
    polarMotionRadians, dCIP=cipCorrectionRadians);
end

function aer = statesToAer(states, rotations, station, ellipsoid)
% Convert GCRF/J2000 positions to station-centred AER using precomputed Earth rotation.
count = size(states, 2);
positionPages = reshape(states(1:3, :), 3, 1, count);
positionEcef = reshape(pagemtimes(rotations, positionPages), 3, count);
[stationX, stationY, stationZ] = geodetic2ecef(ellipsoid, ...
    station.LatitudeDeg, station.LongitudeDeg, station.AltitudeKm, "degrees");
relativeEcef = positionEcef - [stationX; stationY; stationZ];
latitude = deg2rad(station.LatitudeDeg);
longitude = deg2rad(station.LongitudeDeg);
ecefToEnu = [-sin(longitude), cos(longitude), 0; ...
    -sin(latitude) * cos(longitude), -sin(latitude) * sin(longitude), cos(latitude); ...
     cos(latitude) * cos(longitude),  cos(latitude) * sin(longitude), sin(latitude)];
enu = ecefToEnu * relativeEcef;
horizontalRange = hypot(enu(1, :), enu(2, :));
aer = [mod(atan2d(enu(1, :), enu(2, :)), 360).', ...
    atan2d(enu(3, :), horizontalRange).', vecnorm(enu, 2, 1).'];
end

function windows = logicalWindows(epochs, mask)
% Convert a sampled visibility mask into inclusive start/end windows.
transitions = diff([false; mask(:); false]);
startMask = transitions(1:end-1) == 1;
endMask = transitions(2:end) == -1;
windows = table(epochs(startMask), epochs(endMask), ...
    'VariableNames', {'StartUTC', 'EndUTC'});
end

function measurements = simulateMeasurements(epochs, truthAer, visibility, stations)
% Draw independent Gaussian sensor errors from visible reference samples.
measurements = table();
for stationIndex = 1:height(stations)
    allIndices = (1:numel(epochs)).';
    visibleIndices = allIndices(visibility(:, stationIndex));
    truth = truthAer(visibleIndices, :, stationIndex);
    noise = [stations.AngularSigmaDeg(stationIndex) * randn(numel(visibleIndices), 2), ...
        stations.RangeSigmaKm(stationIndex) * randn(numel(visibleIndices), 1)];
    measured = truth + noise;
    measured(:, 1) = mod(measured(:, 1), 360);
    accepted = measured(:, 2) >= 0;
    stationMeasurements = table(epochs(visibleIndices(accepted)), ...
        visibleIndices(accepted), ...
        repmat(string(stations.Properties.RowNames{stationIndex}), sum(accepted), 1), ...
        truth(accepted, 1), truth(accepted, 2), truth(accepted, 3), ...
        measured(accepted, 1), measured(accepted, 2), measured(accepted, 3), ...
        repmat(stations.AngularSigmaDeg(stationIndex), sum(accepted), 1), ...
        repmat(stations.RangeSigmaKm(stationIndex), sum(accepted), 1), ...
        'VariableNames', {'EpochUTC', 'EpochIndex', 'Station', 'TruthAzDeg', 'TruthElDeg', ...
        'TruthRangeKm', 'AzDeg', 'ElDeg', 'RangeKm', 'AngularSigmaDeg', 'RangeSigmaKm'});
    measurements = [measurements; stationMeasurements]; %#ok<AGROW>
end
measurements = sortrows(measurements, "EpochUTC");
end

function solution = solveNavigationCase(measurements, useRange, useJ2, initialGuess, ...
    estimationEpoch, stations, mu, j2, radius, ellipsoid, rotations, integrationOptions)
% Solve in dimensionless coordinates so finite differences treat position and
% velocity corrections at comparable numerical scales.
stateScale = [1e4; 1e4; 1e4; 1; 1; 1];
scaledInitialGuess = initialGuess ./ stateScale;
residualFunction = @(scaledState) navigationResidual(scaledState .* stateScale, ...
    measurements, useRange, ...
    useJ2, estimationEpoch, stations, mu, j2, radius, ellipsoid, rotations, integrationOptions);
options = optimoptions("lsqnonlin", "Algorithm", "levenberg-marquardt", ...
    "Display", "off", "FiniteDifferenceType", "central", ...
    "FunctionTolerance", 1e-10, "StepTolerance", 1e-11, ...
    "OptimalityTolerance", 1e-10, "MaxIterations", 120, ...
    "MaxFunctionEvaluations", 4000, "TypicalX", ones(6, 1));
[scaledState, residualNormSquared, residual, exitFlag, ~, ~, scaledJacobian] = ...
    lsqnonlin(residualFunction, scaledInitialGuess, [], [], options);
estimatedState = scaledState .* stateScale;
jacobian = scaledJacobian / diag(stateScale);

[~, singularValueMatrix, rightSingularVectors] = svd(jacobian, "econ");
singularValues = diag(singularValueMatrix);
rankTolerance = max(size(jacobian)) * eps(max(singularValues));
assert(sum(singularValues > rankTolerance) == 6, ...
    "The navigation geometry is rank deficient.");
covariance = rightSingularVectors * diag(1 ./ singularValues.^2) ...
    * rightSingularVectors.';
covariance = (covariance + covariance.') / 2;
degreesOfFreedom = numel(residual) - numel(estimatedState);
assert(degreesOfFreedom > 0, "The batch solution has no residual degrees of freedom.");

semimajorGradient = semimajorAxisGradient(estimatedState, mu);
solution = emptySolution();
solution.State = estimatedState;
solution.Covariance = covariance;
solution.ResidualNorm = sqrt(residualNormSquared);
solution.Residual = residual;
solution.ExitFlag = exitFlag;
solution.WeightedResidualRms = sqrt(mean(residual.^2));
solution.ReducedChiSquare = residualNormSquared / degreesOfFreedom;
solution.JacobianCondition = singularValues(1) / singularValues(end);
solution.PositionTraceSigma = sqrt(trace(covariance(1:3, 1:3)));
solution.VelocityTraceSigma = sqrt(trace(covariance(4:6, 4:6)));
solution.SemimajorAxisSigma = sqrt(max(0, semimajorGradient * covariance * semimajorGradient.'));
end

function residual = navigationResidual(state, measurements, useRange, useJ2, ...
    estimationEpoch, stations, mu, j2, radius, ellipsoid, rotations, integrationOptions)
% Propagate a trial state, predict every selected observable, and whiten residuals.
[uniqueEpochs, ~, epochMap] = unique(measurements.EpochUTC, "stable");
offsets = seconds(uniqueEpochs - estimationEpoch);
uniqueStates = propagateFromEpoch(state, offsets, mu, j2, radius, useJ2, integrationOptions);
predicted = zeros(height(measurements), 3);
for stationIndex = 1:height(stations)
    stationRows = measurements.Station == string(stations.Properties.RowNames{stationIndex});
    predicted(stationRows, :) = statesToAer( ...
        uniqueStates(:, epochMap(stationRows)), ...
        rotations(:, :, measurements.EpochIndex(stationRows)), ...
        stations(stationIndex, :), ellipsoid);
end
azimuthResidual = wrapTo180Local(measurements.AzDeg - predicted(:, 1)) ...
    ./ measurements.AngularSigmaDeg;
elevationResidual = (measurements.ElDeg - predicted(:, 2)) ...
    ./ measurements.AngularSigmaDeg;
if useRange
    rangeResidual = (measurements.RangeKm - predicted(:, 3)) ...
        ./ measurements.RangeSigmaKm;
    residual = reshape([azimuthResidual, elevationResidual, rangeResidual].', [], 1);
else
    residual = reshape([azimuthResidual, elevationResidual].', [], 1);
end
end

function gradient = semimajorAxisGradient(state, mu)
% Differentiate the vis-viva semimajor axis directly with respect to Cartesian state.
position = state(1:3);
velocity = state(4:6);
radius = norm(position);
semimajorAxis = 1 / (2 / radius - dot(velocity, velocity) / mu);
gradient = [2 * semimajorAxis^2 * position.' / radius^3, ...
    2 * semimajorAxis^2 * velocity.' / mu];
end

function assertSemimajorAxisGradient(state, mu)
% Compare the analytical vis-viva gradient with central finite differences.
analytical = semimajorAxisGradient(state, mu);
steps = [1e-3; 1e-3; 1e-3; 1e-7; 1e-7; 1e-7];
numerical = zeros(1, 6);
for component = 1:6
    perturbation = zeros(6, 1);
    perturbation(component) = steps(component);
    numerical(component) = (semimajorAxis(state + perturbation, mu) ...
        - semimajorAxis(state - perturbation, mu)) / (2 * steps(component));
end
relativeError = norm(analytical - numerical) / max(norm(numerical), eps);
assert(relativeError < 1e-5, ...
    "The analytical semimajor-axis gradient failed finite-difference verification.");
end

function value = semimajorAxis(state, mu)
% Evaluate semimajor axis from Cartesian state through the vis-viva equation.
value = 1 / (2 / norm(state(1:3)) - dot(state(4:6), state(4:6)) / mu);
end

function solution = emptySolution()
% Define one fixed result shape so six cases can be preallocated without helper files.
solution = struct('State', zeros(6, 1), 'Covariance', zeros(6), ...
    'ResidualNorm', NaN, 'Residual', [], 'ExitFlag', NaN, ...
    'WeightedResidualRms', NaN, 'ReducedChiSquare', NaN, ...
    'JacobianCondition', NaN, ...
    'PositionTraceSigma', NaN, 'VelocityTraceSigma', NaN, ...
    'SemimajorAxisSigma', NaN);
end

function wrapped = wrapTo180Local(angle)
% Map angular residuals to the principal interval [-180, 180).
wrapped = mod(angle + 180, 360) - 180;
end

function artifact = writeTemporaryTle(line1, line2)
% Materialize the embedded two-line set only for the Aerospace Toolbox file API.
filePath = string(tempname) + ".tle";
fileIdentifier = fopen(filePath, "w");
assert(fileIdentifier >= 0, "Unable to create the temporary TLE file.");
fileCleanup = onCleanup(@()fclose(fileIdentifier));
fprintf(fileIdentifier, "%s\n%s\n", line1, line2);
clear fileCleanup;
artifact = struct('File', filePath, 'Cleanup', onCleanup(@()delete(filePath)));
end

function validateTle(line1, line2)
% Enforce the fixed-column length, line numbers, and NORAD checksum.
assert(numel(line1) == 69 && numel(line2) == 69, ...
    "Each TLE line must contain exactly 69 characters.");
assert(line1(1) == '1' && line2(1) == '2', "TLE line numbers are invalid.");
assert(tleChecksum(line1(1:68)) == str2double(line1(69)), ...
    "TLE line 1 checksum is invalid.");
assert(tleChecksum(line2(1:68)) == str2double(line2(69)), ...
    "TLE line 2 checksum is invalid.");
end

function checksum = tleChecksum(line)
% Compute the NORAD modulo-10 checksum: digits count normally and minus signs count as one.
checksum = 0;
for character = line
    if isstrprop(character, "digit")
        checksum = checksum + str2double(character);
    elseif character == '-'
        checksum = checksum + 1;
    end
end
checksum = mod(checksum, 10);
end

function plotVisibilityProfiles(epochs, aer, visibility, stations, figureName, fileName, saveFlag, folder)
% Plot the complete azimuth/elevation histories and shade every visible sample.
figure("Name", figureName, "Color", "w");
tiledlayout(2, 2, "TileSpacing", "compact");
for stationIndex = 1:height(stations)
    stationName = stations.Properties.RowNames{stationIndex};
    azimuth = aer(:, 1, stationIndex);
    if stationIndex == 1
        azimuth = wrapTo180Local(azimuth);
    end
    nexttile(stationIndex);
    plot(epochs, azimuth, "k", "LineWidth", 1.2);
    grid on;
    ylabel("Azimuth / deg");
    title(stationName);
    nexttile(stationIndex + 2);
    plot(epochs, aer(:, 2, stationIndex), "k", "LineWidth", 1.2);
    hold on;
    visible = visibility(:, stationIndex);
    area(epochs, max(0, aer(:, 2, stationIndex)) .* visible, ...
        "FaceColor", [0.45, 0.70, 0.20], "FaceAlpha", 0.35, "EdgeColor", "none");
    yline(0, ":");
    grid on;
    ylabel("Elevation / deg");
end
saveNamedFigure(gcf, fileName, saveFlag, folder);
end

function plotVisibilityZooms(epochs, aer, visibility, stations, figureName, fileName, saveFlag, folder)
% Reproduce close views of the single pass observed by each station.
figure("Name", figureName, "Color", "w");
tiledlayout(2, 2, "TileSpacing", "compact");
for stationIndex = 1:height(stations)
    visibleIndices = find(visibility(:, stationIndex));
    assert(~isempty(visibleIndices), "No visibility samples are available for %s.", ...
        stations.Properties.RowNames{stationIndex});
    padding = 2;
    selected = max(1, visibleIndices(1) - padding): ...
        min(numel(epochs), visibleIndices(end) + padding);
    azimuth = aer(selected, 1, stationIndex);
    if stationIndex == 1
        azimuth = wrapTo180Local(azimuth);
    end
    nexttile(stationIndex);
    plot(epochs(selected), azimuth, "k", "LineWidth", 1.2);
    grid on;
    ylabel("Azimuth / deg");
    title(stations.Properties.RowNames{stationIndex});
    nexttile(stationIndex + 2);
    plot(epochs(selected), aer(selected, 2, stationIndex), "k", "LineWidth", 1.2);
    yline(0, ":");
    grid on;
    ylabel("Elevation / deg");
end
saveNamedFigure(gcf, fileName, saveFlag, folder);
end

function plotMeasurementResiduals(measurements, stations, figureName, fileName, saveFlag, folder)
% Verify the simulated Gaussian noise against the requested three-sigma limits.
figure("Name", figureName, "Color", "w");
tiledlayout(3, 2, "TileSpacing", "compact");
for stationIndex = 1:height(stations)
    rows = measurements.Station == string(stations.Properties.RowNames{stationIndex});
    times = measurements.EpochUTC(rows);
    residuals = [measurements.RangeKm(rows) - measurements.TruthRangeKm(rows), ...
        wrapTo180Local(measurements.AzDeg(rows) - measurements.TruthAzDeg(rows)), ...
        measurements.ElDeg(rows) - measurements.TruthElDeg(rows)];
    limits = 3 * [stations.RangeSigmaKm(stationIndex), ...
        stations.AngularSigmaDeg(stationIndex), stations.AngularSigmaDeg(stationIndex)];
    labels = ["Range residual / km", "Azimuth residual / deg", "Elevation residual / deg"];
    for measurementType = 1:3
        nexttile((measurementType - 1) * 2 + stationIndex);
        plot(times, residuals(:, measurementType), ".", ...
            "Color", [0.35, 0.65, 0.05], "MarkerSize", 6);
        hold on;
        yline(limits(measurementType), "--k");
        yline(-limits(measurementType), "--k");
        grid on;
        ylabel(labels(measurementType));
        if measurementType == 1
            title(stations.Properties.RowNames{stationIndex});
        end
    end
end
saveNamedFigure(gcf, fileName, saveFlag, folder);
end

function plotIndividualTrajectoryErrors(normalizedTime, positionErrors, velocityErrors, figureName, fileName, saveFlag, folder)
% Show each batch solution separately so the periapsis error peaks remain readable.
figure("Name", figureName, "Color", "w");
tiledlayout(6, 2, "TileSpacing", "compact");
for caseIndex = 1:6
    nexttile;
    semilogy(normalizedTime, max(positionErrors(:, caseIndex), eps), "k", "LineWidth", 1.2);
    grid on;
    ylabel(sprintf("||\\Delta r_%d|| / km", caseIndex));
    nexttile;
    semilogy(normalizedTime, max(velocityErrors(:, caseIndex), eps), "k", "LineWidth", 1.2);
    grid on;
    ylabel(sprintf("||\\Delta v_%d|| / km/s", caseIndex));
end
xlabel("t / T");
saveNamedFigure(gcf, fileName, saveFlag, folder);
end

function plotCombinedTrajectoryErrors(normalizedTime, positionErrors, velocityErrors, figureName, fileName, saveFlag, folder)
% Overlay all six cases to compare data volume and force-model effects directly.
figure("Name", figureName, "Color", "w");
tiledlayout(2, 1, "TileSpacing", "compact");
nexttile;
semilogy(normalizedTime, max(positionErrors, eps), "LineWidth", 1.3);
grid on;
ylabel("||\Delta r|| / km");
legend(["I", "II", "III", "IV", "V", "VI"], ...
    "Location", "south", "Orientation", "horizontal");
nexttile;
semilogy(normalizedTime, max(velocityErrors, eps), "LineWidth", 1.3);
grid on;
ylabel("||\Delta v|| / km/s");
xlabel("t / T");
saveNamedFigure(gcf, fileName, saveFlag, folder);
end

function saveNamedFigure(figureHandle, fileName, saveFlag, folder)
% Export only on request while keeping descriptive and stable names in the script.
if ~saveFlag
    return;
end
if ~isfolder(folder)
    mkdir(folder);
end
% Hide interactive controls so exported research figures contain only data.
axesHandles = findall(figureHandle, "Type", "axes");
for axisIndex = 1:numel(axesHandles)
    axesHandles(axisIndex).Toolbar.Visible = "off";
end
exportgraphics(figureHandle, fullfile(folder, string(fileName) + ".png"), ...
    "Resolution", 300);
end
