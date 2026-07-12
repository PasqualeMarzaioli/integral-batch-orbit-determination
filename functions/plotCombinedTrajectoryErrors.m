% plotCombinedTrajectoryErrors.m — Overlay all six case error norms.
% Shared semilog position and velocity panels compare data volume and
% force-model effects across cases I-VI on a common normalized time axis.
% Author: Pasquale Marzaioli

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
