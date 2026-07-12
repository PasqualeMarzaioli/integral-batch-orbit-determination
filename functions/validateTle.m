% validateTle.m — Validate TLE line length, numbers, and checksums.
% Enforces NORAD fixed format: 69 characters per line, line numbers 1/2,
% and modulo-10 checksums on both lines via tleChecksum.
% Author: Pasquale Marzaioli

function validateTle(line1, line2)
% Enforce the fixed-column length, line numbers, and NORAD checksum.
assert(numel(line1) == 69 && numel(line2) == 69, ...
    "Each TLE line must contain exactly 69 characters.");
assert(line1(1) == '1' && line2(1) == '2', "TLE line numbers are invalid.");
assert(tleChecksum(line1(1:68)) == str2double(line1(69)), ...
    "TLE line 1 checksum is invalid.");
assert(tleChecksum(line2(1:68)) == str2double(line2(69)), ...
    "TLE line 2 checksum is invalid.");
end
