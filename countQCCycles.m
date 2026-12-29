
function [cycleCounts, totalCycles] = countQCCycles( ...
    shifts, Z, maxCycleLength)
% COUNTQCCYCLES Count simple QC-LDPC cycles without edge contributions.
%
% Uses the protograph shift-sum detector as a fast zero-cycle
% prefilter. Exact counting is performed when cycles are detected.

    validateattributes(maxCycleLength, {'numeric'}, ...
        {'scalar', 'integer', '>=', 4, 'finite'});

    if mod(maxCycleLength, 2) ~= 0
        error('maxCycleLength must be even.');
    end

    % The minimum-girth detector checks all even lengths from 4
    % through maxCycleLength.
    requestedMinimumGirth = maxCycleLength + 2;

    isValid = checkQCLDPCMinimumGirth( ...
        shifts, Z, requestedMinimumGirth);

    if isValid

        cycleCounts = zeros(1, maxCycleLength + 1);
        totalCycles = 0;

        return;
    end

    % The candidate contains at least one forbidden cycle.
    % Perform exact simple-cycle counting, without contributions.
    [cycleCounts, ~, totalCycles] = analyzeQCCycles( ...
        shifts, Z, maxCycleLength, false);
end
