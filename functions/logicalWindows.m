% logicalWindows.m — Boolean visibility mask to start/end epoch table.
% Finds rising/falling edges of a sampled logical mask and returns a
% table of inclusive StartUTC / EndUTC windows for each contiguous pass.
% Author: Pasquale Marzaioli

function windows = logicalWindows(epochs, mask)
% Convert a sampled visibility mask into inclusive start/end windows.
transitions = diff([false; mask(:); false]);
startMask = transitions(1:end-1) == 1;
endMask = transitions(2:end) == -1;
windows = table(epochs(startMask), epochs(endMask), ...
    'VariableNames', {'StartUTC', 'EndUTC'});
end
