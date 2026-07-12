% plotVisibilityProfiles.m — Full azimuth/elevation with visibility shade.
% 2-by-2 layout: azimuth and elevation per station over the full arc,
% with green area fill on positive elevation during visible samples.
% Author: Pasquale Marzaioli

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
