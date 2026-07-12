% semimajorAxis.m — Semimajor axis from Cartesian state (vis-viva).
% Evaluates a = 1 / (2/r - v^2/mu) for two-body orbits (elliptic when a>0).
% Author: Pasquale Marzaioli

function value = semimajorAxis(state, mu)
% Evaluate semimajor axis from Cartesian state through the vis-viva equation.
value = 1 / (2 / norm(state(1:3)) - dot(state(4:6), state(4:6)) / mu);
end
