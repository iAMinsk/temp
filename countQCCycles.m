function [cycleCounts, totalCycles] = countQCCycles( ...
    shifts, Z, maxCycleLength)
% COUNTQCCYCLES Count simple QC-LDPC cycles without edge contributions.
%
% Uses modular shift accumulation directly during DFS.
% Does not construct the lifted Tanner graph.
% Does not calculate protograph edge contributions.

    [cycleCounts, ~, totalCycles] = analyzeQCCycles( ...
        shifts, Z, maxCycleLength, false);
end
