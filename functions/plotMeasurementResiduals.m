% plotMeasurementResiduals.m — Simulated noise vs 3-sigma sensor limits.
% Per station: range, azimuth, and elevation residuals as scatter plots
% with horizontal +/- 3-sigma lines from the station noise model.
% Author: Pasquale Marzaioli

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
