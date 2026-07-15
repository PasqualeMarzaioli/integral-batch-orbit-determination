% wrapTo180Local.m — Wrap degree angles into [-180, 180).
% Maps any real angle (deg) onto the principal branch without relying on
% Mapping Toolbox wrapTo180. Used for azimuth residuals so a branch-cut
% crossing does not look like a large measurement error.
% Math: wrapped = mod(angle + 180, 360) - 180.
% Author: Pasquale Marzaioli

function wrapped = wrapTo180Local(angle)
% Map angular residuals to the principal interval [-180, 180).
wrapped = mod(angle + 180, 360) - 180;
end
