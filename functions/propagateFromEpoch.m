% propagateFromEpoch.m — Propagate Cartesian state to monotonic offsets.
% Integrates with ode113 from the estimation epoch to every requested
% time offset. If the first offset is not zero, prepends t=0 and drops
% that sample so duplicate-free measurement epochs stay aligned.
% Variable-step ode113 suits sparse AER sampling better than fixed RK4.
% Author: Pasquale Marzaioli

function history = propagateFromEpoch(initialState, offsets, mu, j2, radius, useJ2, options)
% Propagate once to a monotonic set of offsets, preserving duplicate-free epochs.
offsets = offsets(:);
if offsets(1) == 0
    requestedTimes = offsets;
    removeInitial = false;
else
    requestedTimes = [0; offsets];
    removeInitial = true;
end
[~, integrated] = ode113(@(time, state) orbitalDynamics( ...
    time, state, mu, j2, radius, useJ2), requestedTimes, initialState, options);
if removeInitial
    integrated = integrated(2:end, :);
end
history = integrated.';
end
