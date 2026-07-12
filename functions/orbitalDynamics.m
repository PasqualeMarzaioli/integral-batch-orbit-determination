% orbitalDynamics.m — Two-body ODE with optional J2 perturbation.
% Right-hand side for ode113: Keplerian acceleration plus optional first
% zonal harmonic. Same J2 model as j2Dynamics, but scalar-state form for
% the MATLAB ODE suite (time unused; autonomous dynamics).
% Physics: a = -mu r/r^3 + optional J2 term with factor
%   (3/2) J2 mu Re^2 / r^5 and the usual (5 z^2/r^2 - 1/3) structure.
% Author: Pasquale Marzaioli

function derivative = orbitalDynamics(~, state, mu, j2, equatorialRadius, useJ2)
% Evaluate two-body acceleration with the optional first zonal harmonic correction.
position = state(1:3);
radius = norm(position);
acceleration = -mu * position / radius^3;
if useJ2
    zRatioSquared = (position(3) / radius)^2;
    factor = 1.5 * j2 * mu * equatorialRadius^2 / radius^5;
    acceleration = acceleration + factor * [ ...
        position(1) * (5 * zRatioSquared - 1); ...
        position(2) * (5 * zRatioSquared - 1); ...
        position(3) * (5 * zRatioSquared - 3)];
end
derivative = [state(4:6); acceleration];
end
