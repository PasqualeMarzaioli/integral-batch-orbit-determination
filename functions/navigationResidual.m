% navigationResidual.m — Whitened AER residuals for a trial epoch state.
% Propagates the trial Cartesian state to all unique measurement epochs,
% predicts station AER, and returns stacked whitened residuals
%   (az_meas - az_pred)/sigma_ang  (with wrapTo180Local),
%   (el_meas - el_pred)/sigma_ang,
%   optional (range_meas - range_pred)/sigma_range.
% Whitening makes the least-squares cost equal to a chi-square statistic.
% Author: Pasquale Marzaioli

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
