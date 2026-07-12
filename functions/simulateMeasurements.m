% simulateMeasurements.m — Noisy AER measurements with horizon rejection.
% For each station and visible epoch, adds independent Gaussian noise to
% truth AER, wraps azimuth to [0, 360), and rejects samples whose noisy
% elevation falls below the horizon (el < 0).
% Author: Pasquale Marzaioli

function measurements = simulateMeasurements(epochs, truthAer, visibility, stations)
% Draw independent Gaussian sensor errors and reject noisy sub-horizon angles.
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
