% tleChecksum.m — NORAD modulo-10 TLE line checksum.
% Digits contribute their face value; minus signs count as one; all other
% characters are ignored. Result is checksum mod 10 (last column of a TLE).
% Author: Pasquale Marzaioli

function checksum = tleChecksum(line)
% Compute the NORAD modulo-10 checksum: digits count normally and minus signs count as one.
checksum = 0;
for character = line
    if isstrprop(character, "digit")
        checksum = checksum + str2double(character);
    elseif character == '-'
        checksum = checksum + 1;
    end
end
checksum = mod(checksum, 10);
end
