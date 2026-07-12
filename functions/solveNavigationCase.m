% solveNavigationCase.m — Batch least-squares orbit determination case.
% Solves a scaled nonlinear least-squares problem with lsqnonlin
% (Levenberg-Marquardt). State scaling [1e4;1e4;1e4;1;1;1] balances
% position (km) and velocity (km/s) for finite differences.
% Covariance from the SVD of the whitened Jacobian:
%   P = V diag(1/sigma_i^2) V^T.
% Also reports reduced chi-square, condition number, and semimajor-axis
% sigma via the analytical vis-viva gradient.
% Author: Pasquale Marzaioli

function solution = solveNavigationCase(measurements, useRange, useJ2, initialGuess, ...
    estimationEpoch, stations, mu, j2, radius, ellipsoid, rotations, integrationOptions)
% Solve in dimensionless coordinates so finite differences treat position and
% velocity corrections at comparable numerical scales.
stateScale = [1e4; 1e4; 1e4; 1; 1; 1];
scaledInitialGuess = initialGuess ./ stateScale;
residualFunction = @(scaledState) navigationResidual(scaledState .* stateScale, ...
    measurements, useRange, ...
    useJ2, estimationEpoch, stations, mu, j2, radius, ellipsoid, rotations, integrationOptions);
options = optimoptions("lsqnonlin", "Algorithm", "levenberg-marquardt", ...
    "Display", "off", "FiniteDifferenceType", "central", ...
    "FunctionTolerance", 1e-10, "StepTolerance", 1e-11, ...
    "OptimalityTolerance", 1e-10, "MaxIterations", 120, ...
    "MaxFunctionEvaluations", 4000, "TypicalX", ones(6, 1));
[scaledState, residualNormSquared, residual, exitFlag, ~, ~, scaledJacobian] = ...
    lsqnonlin(residualFunction, scaledInitialGuess, [], [], options);
estimatedState = scaledState .* stateScale;
jacobian = scaledJacobian / diag(stateScale);

[~, singularValueMatrix, rightSingularVectors] = svd(jacobian, "econ");
singularValues = diag(singularValueMatrix);
rankTolerance = max(size(jacobian)) * eps(max(singularValues));
assert(sum(singularValues > rankTolerance) == 6, ...
    "The navigation geometry is rank deficient.");
covariance = rightSingularVectors * diag(1 ./ singularValues.^2) ...
    * rightSingularVectors.';
covariance = (covariance + covariance.') / 2;
degreesOfFreedom = numel(residual) - numel(estimatedState);
assert(degreesOfFreedom > 0, "The batch solution has no residual degrees of freedom.");

semimajorGradient = semimajorAxisGradient(estimatedState, mu);
solution = emptySolution();
solution.State = estimatedState;
solution.Covariance = covariance;
solution.ResidualNorm = sqrt(residualNormSquared);
solution.Residual = residual;
solution.ExitFlag = exitFlag;
solution.WeightedResidualRms = sqrt(mean(residual.^2));
solution.ReducedChiSquare = residualNormSquared / degreesOfFreedom;
solution.JacobianCondition = singularValues(1) / singularValues(end);
solution.PositionTraceSigma = sqrt(trace(covariance(1:3, 1:3)));
solution.VelocityTraceSigma = sqrt(trace(covariance(4:6, 4:6)));
solution.SemimajorAxisSigma = sqrt(max(0, semimajorGradient * covariance * semimajorGradient.'));
end
