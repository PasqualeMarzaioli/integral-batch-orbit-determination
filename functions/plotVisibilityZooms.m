% plotVisibilityZooms.m — Zoomed azimuth/elevation around each pass.
% Same 2-by-2 station layout as plotVisibilityProfiles, but limited to
% a small padding around the visible indices of each station's pass.
% Author: Pasquale Marzaioli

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
