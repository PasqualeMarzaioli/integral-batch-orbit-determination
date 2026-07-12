% semimajorAxisGradient.m — Analytical da/dx from the vis-viva equation.
% For a = 1 / (2/r - v^2/mu), differentiation yields
%   da/dr = 2 a^2 r^T / r^3,   da/dv = 2 a^2 v^T / mu.
% Used to map state covariance into semimajor-axis uncertainty via
%   sigma_a^2 = (da/dx) P (da/dx)^T.
% Author: Pasquale Marzaioli

function gradient = semimajorAxisGradient(state, mu)
% Differentiate the vis-viva semimajor axis directly with respect to Cartesian state.
position = state(1:3);
velocity = state(4:6);
radius = norm(position);
semimajorAxis = 1 / (2 / radius - dot(velocity, velocity) / mu);
gradient = [2 * semimajorAxis^2 * position.' / radius^3, ...
    2 * semimajorAxis^2 * velocity.' / mu];
end
