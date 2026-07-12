% statesToAer.m — Inertial states to station-centred azimuth/elevation/range.
% Rotates GCRF/J2000 positions into ECEF, forms the topocentric ENU vector
% relative to the ground station, then returns AER:
%   az = atan2(E, N) in [0, 360),  el = atan2(U, horiz),  range = ||ENU||.
% Author: Pasquale Marzaioli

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
