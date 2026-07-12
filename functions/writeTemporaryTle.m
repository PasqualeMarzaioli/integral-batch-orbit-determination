% writeTemporaryTle.m — Write embedded TLE lines to a temporary file.
% Aerospace Toolbox satellite() expects a file path; this helper materializes
% the two-line element set and returns a cleanup handle that deletes it.
% Author: Pasquale Marzaioli

function artifact = writeTemporaryTle(line1, line2)
% Materialize the embedded two-line set only for the Aerospace Toolbox file API.
filePath = string(tempname) + ".tle";
fileIdentifier = fopen(filePath, "w");
assert(fileIdentifier >= 0, "Unable to create the temporary TLE file.");
fileCleanup = onCleanup(@()fclose(fileIdentifier));
fprintf(fileIdentifier, "%s\n%s\n", line1, line2);
clear fileCleanup;
artifact = struct('File', filePath, 'Cleanup', onCleanup(@()delete(filePath)));
end
