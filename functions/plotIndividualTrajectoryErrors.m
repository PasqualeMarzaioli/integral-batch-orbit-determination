% plotIndividualTrajectoryErrors.m — Per-case position/velocity error norms.
% 6-by-2 semilog panels so periapsis error peaks remain readable for each
% of the six batch navigation cases separately.
% Author: Pasquale Marzaioli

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
