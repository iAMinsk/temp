clear;
clc;

rng(42);

% ============================================================
% QC-LDPC construction parameters
% ============================================================

K = 96;
N = 192;

rowWeight = 6;
colWeight = 3;

minGirth = 10;

% ============================================================
% RUN 1: Measure actual execution time without profiling
% ============================================================

fprintf('\n========================================\n');
fprintf('RUN 1: Normal execution\n');
fprintf('========================================\n');

rng(42);

tic;

[H, shifts, Z, info] = makeQCLDPC( ...
    K, N, rowWeight, colWeight, minGirth);

normalExecutionTime = toc;

fprintf('\nNormal execution time: %.6f seconds\n', ...
    normalExecutionTime);


% ============================================================
% RUN 2: MATLAB Profiler
% ============================================================
% This second run provides function-level and line-level data.
% Profiling introduces some overhead, so its execution time
% should not be treated as the actual execution time.

fprintf('\n========================================\n');
fprintf('RUN 2: MATLAB Profiler\n');
fprintf('========================================\n');

rng(42);

profile clear;
profile on;

try

    makeQCLDPC( ...
        K, N, rowWeight, colWeight, minGirth);

catch ME

    profile off;
    rethrow(ME);

end

profile off;

% Retrieve profiling results.
profileData = profile('info');

% ============================================================
% DISPLAY FUNCTION-LEVEL PROFILING RESULTS
% ============================================================

% ============================================================
% DISPLAY FUNCTION-LEVEL PROFILING RESULTS
% ============================================================

functionTable = profileData.FunctionTable;

% Inspect available fields.
availableFields = fieldnames(functionTable);

disp('Available profiler fields:');
disp(availableFields);

functionNames = string({functionTable.CompleteName})';
numCalls = [functionTable.NumCalls]';
totalTimes = [functionTable.TotalTime]';

% SelfTime may not be available in some MATLAB versions.
if isfield(functionTable, 'SelfTime')
    selfTimes = [functionTable.SelfTime]';
else
    warning(['SelfTime is unavailable in this MATLAB version. ', ...
             'Using NaN for SelfTime.']);

    selfTimes = NaN(size(totalTimes));
end

averageTimes = NaN(size(totalTimes));

validCalls = numCalls > 0;

averageTimes(validCalls) = ...
    totalTimes(validCalls) ./ numCalls(validCalls);

results = table( ...
    functionNames, ...
    numCalls, ...
    totalTimes, ...
    selfTimes, ...
    averageTimes, ...
    'VariableNames', { ...
        'Function', ...
        'Calls', ...
        'TotalTime_s', ...
        'SelfTime_s', ...
        'AverageTime_s'});

results = sortrows(results, 'TotalTime_s', 'descend');

fprintf('\n========================================\n');
fprintf('FUNCTION PROFILING RESULTS\n');
fprintf('========================================\n');

disp(results);

% ============================================================
% DISPLAY CONSTRUCTION STATISTICS
% ============================================================

fprintf('\n========================================\n');
fprintf('CONSTRUCTION STATISTICS\n');
fprintf('========================================\n');

fprintf('Normal execution time: %.6f seconds\n', ...
    normalExecutionTime);

fprintf('Topology attempts: %d\n', ...
    info.topologyAttempts);

if ~isempty(info.optimizerInfo)

    fprintf('Optimization iterations: %d\n', ...
        info.optimizerInfo.iterations);

    fprintf('Initial forbidden cycles: %d\n', ...
        info.optimizerInfo.initialForbiddenCycles);

    fprintf('Final forbidden cycles: %d\n', ...
        info.optimizerInfo.finalForbiddenCycles);

end

fprintf('Selected lifting factor: %d\n', Z);

% ============================================================
% OPEN MATLAB PROFILER VIEWER
% ============================================================

profile viewer;
