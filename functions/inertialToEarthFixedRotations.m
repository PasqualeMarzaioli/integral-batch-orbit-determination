% inertialToEarthFixedRotations.m — Build reproducible GCRF-to-ITRF rotations.
% Interpolates the measured IERS records pinned by this fixed 2025 experiment
% and applies the IAU-2000/2006 transformation without runtime data downloads.
% Author: Pasquale Marzaioli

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
