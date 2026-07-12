% assertSemimajorAxisGradient.m — Finite-difference check of da/dx.
% Compares the analytical vis-viva gradient against central differences
% with mixed position/velocity step sizes; asserts relative error < 1e-5.
% Author: Pasquale Marzaioli

function assertSemimajorAxisGradient(state, mu)
% Compare the analytical vis-viva gradient with central finite differences.
analytical = semimajorAxisGradient(state, mu);
steps = [1e-3; 1e-3; 1e-3; 1e-7; 1e-7; 1e-7];
numerical = zeros(1, 6);
for component = 1:6
    perturbation = zeros(6, 1);
    perturbation(component) = steps(component);
    numerical(component) = (semimajorAxis(state + perturbation, mu) ...
        - semimajorAxis(state - perturbation, mu)) / (2 * steps(component));
end
relativeError = norm(analytical - numerical) / max(norm(numerical), eps);
assert(relativeError < 1e-5, ...
    "The analytical semimajor-axis gradient failed finite-difference verification.");
end
