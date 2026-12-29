clear;
clc;

% Use an actual shift matrix from your construction.
% Example:
% shifts = ...;

Z = 8;
maxCycleLength = 8;

fprintf('Benchmarking cycle analysis...\n');

% Full analysis
fullTime = timeit(@() analyzeQCCycles( ...
    shifts, Z, maxCycleLength, true));

% Count-only analysis
countTime = timeit(@() countQCCycles( ...
    shifts, Z, maxCycleLength));

% Existence-only analysis
existenceTime = timeit(@() checkQCLDPCMinimumGirth( ...
    shifts, Z, maxCycleLength + 2));

fprintf('\nResults:\n');
fprintf('Full analysis:       %.6f s\n', fullTime);
fprintf('Count-only analysis: %.6f s\n', countTime);
fprintf('Existence-only:      %.6f s\n', existenceTime);

fprintf('\nCount-only speed ratio: %.2fx\n', ...
    fullTime / countTime);
