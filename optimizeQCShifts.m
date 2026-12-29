function [optimizedShifts, info] = optimizeQCShifts( ...
    shifts, Z, minGirth, maxIterations, maxEdgesPerIteration)
% OPTIMIZEQCSHIFTS
% Greedy optimization of QC-LDPC shifts using protograph edge contributions.
%
% ALGORITHM:
%   1. Calculate forbidden-cycle contributions for all present entries.
%   2. Select the single entry with the highest contribution.
%   3. Test every alternative shift for that entry.
%   4. Select the shift producing the minimum contribution for that entry.
%   5. Randomly break ties between equally good candidate shifts.
%   6. Accept the change only if it strictly reduces the contribution.
%   7. Repeat until no forbidden cycles remain or no improvement exists.
%
% INPUTS:
%   shifts                 - Initial protograph shift matrix.
%   Z                      - Lifting factor.
%   minGirth               - Required minimum girth.
%   maxIterations          - Maximum number of accepted updates.
%                            Default: 100.
%   maxEdgesPerIteration   - Retained for compatibility with the previous
%                            function interface. It is no longer used:
%                            exactly one edge is optimized per iteration.
%
% OUTPUTS:
%   optimizedShifts - Optimized shift matrix.
%   info            - Optimization statistics.
%
% NOTE:
%   analyzeQCCycles must return:
%       cycleCounts
%       edgeContribution
%       totalCycles
%
%   Each protograph entry must be counted at most once per cycle.

    % ---------------------------------------------------------------
    % Default arguments
    % ---------------------------------------------------------------

    if nargin < 4 || isempty(maxIterations)
        maxIterations = 100;
    end

    if nargin < 5
        maxEdgesPerIteration = [];
    end

    % Retain the old fifth argument for compatibility.
    % It is intentionally not used in the revised algorithm.
    %#ok<NASGU>

    % ---------------------------------------------------------------
    % Validate inputs
    % ---------------------------------------------------------------

    validateattributes(Z, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});

    validateattributes(minGirth, {'numeric'}, ...
        {'scalar', 'integer', '>=', 4, 'finite'});

    validateattributes(maxIterations, {'numeric'}, ...
        {'scalar', 'integer', 'nonnegative', 'finite'});

    if mod(minGirth, 2) ~= 0
        error('minGirth must be even.');
    end

    optimizedShifts = shifts;

    % ---------------------------------------------------------------
    % Initialize information structure
    % ---------------------------------------------------------------

    info = struct();

    info.initialForbiddenCycles = 0;
    info.finalForbiddenCycles = 0;

    info.iterations = 0;
    info.converged = false;
    info.localMinimumReached = false;

    info.history = [];
    info.selectedEdges = zeros(0, 2);
    info.selectedShifts = zeros(0, 1);
    info.selectedContributions = zeros(0, 2);

    % ---------------------------------------------------------------
    % A minimum girth of 4 imposes no forbidden cycle lengths.
    % ---------------------------------------------------------------

    if minGirth == 4
        info.converged = true;
        return;
    end

    maxCycleLength = minGirth - 2;

    % ---------------------------------------------------------------
    % Initial cycle analysis
    % ---------------------------------------------------------------

    [cycleCounts, edgeContribution, totalCycles] = ...
        analyzeQCCycles(optimizedShifts, Z, maxCycleLength);

    info.initialForbiddenCycles = totalCycles;
    info.history = totalCycles;

    if totalCycles == 0
        info.finalForbiddenCycles = 0;
        info.converged = true;
        return;
    end

    % ---------------------------------------------------------------
    % Main optimization loop
    % ---------------------------------------------------------------

    for iteration = 1:maxIterations

        % Find all present protograph entries.
        validEdges = find(optimizedShifts >= 0);

        currentContributions = edgeContribution(validEdges);

        % Select the single entry with the maximum contribution.
        maximumContribution = max(currentContributions);

        if maximumContribution == 0
            error(['Inconsistent cycle analysis: forbidden cycles ', ...
                   'exist, but every edge contribution is zero.']);
        end

        % If several edges have the same maximum contribution,
        % select the first one deterministically.
        selectedIndex = find( ...
            currentContributions == maximumContribution, 1, 'first');

        selectedLinearIndex = validEdges(selectedIndex);

        [row, col] = ind2sub( ...
            size(optimizedShifts), selectedLinearIndex);

        oldShift = optimizedShifts(row, col);

        % -----------------------------------------------------------
        % Evaluate every alternative shift for the selected entry.
        % -----------------------------------------------------------

        bestContribution = inf;

        candidateShiftsWithMinimum = [];

        candidateCounts = {};
        candidateContributions = {};
        candidateTotals = [];

        for newShift = 0:Z-1

            % Do not test the current shift.
            if newShift == oldShift
                continue;
            end

            % Modify only the selected entry.
            candidateMatrix = optimizedShifts;
            candidateMatrix(row, col) = newShift;

            % Analyze the candidate matrix.
            [newCounts, newEdgeContribution, newTotal] = ...
                analyzeQCCycles(candidateMatrix, Z, maxCycleLength);

            % IMPORTANT:
            % The objective is the contribution of the selected entry,
            % NOT the total number of forbidden cycles.
            newContribution = newEdgeContribution(row, col);

            % A better candidate has been found.
            if newContribution < bestContribution

                bestContribution = newContribution;

                candidateShiftsWithMinimum = newShift;

                candidateCounts = {newCounts};
                candidateContributions = {newEdgeContribution};
                candidateTotals = newTotal;

            % Another candidate has the same minimum contribution.
            elseif newContribution == bestContribution

                candidateShiftsWithMinimum(end+1) = newShift;

                candidateCounts{end+1} = newCounts;
                candidateContributions{end+1} = newEdgeContribution;
                candidateTotals(end+1) = newTotal;
            end
        end

        % -----------------------------------------------------------
        % Check whether the selected entry can be improved.
        % -----------------------------------------------------------

        if isempty(candidateShiftsWithMinimum) || ...
                bestContribution >= maximumContribution

            info.localMinimumReached = true;
            break;
        end

        % -----------------------------------------------------------
        % Random tie-breaking
        % -----------------------------------------------------------

        % Randomly select among all candidate shifts that produce
        % the same minimum contribution.
        chosenIndex = randi(numel(candidateShiftsWithMinimum));

        chosenShift = candidateShiftsWithMinimum(chosenIndex);

       % -----------------------------------------------------------
% Verify cycle-count consistency before updating the state.
% -----------------------------------------------------------

% Preserve the previous total cycle count.
previousTotalCycles = totalCycles;

% The expected change is determined by the cycles containing
% the selected protograph entry.
expectedTotal = previousTotalCycles ...
    - maximumContribution + bestContribution;

actualTotal = candidateTotals(chosenIndex);

if actualTotal ~= expectedTotal
    fprintf('\nCycle contribution consistency failure:\n');
    fprintf('Previous total cycles: %d\n', previousTotalCycles);
    fprintf('Old edge contribution: %d\n', maximumContribution);
    fprintf('New edge contribution: %d\n', bestContribution);
    fprintf('Expected total cycles: %d\n', expectedTotal);
    fprintf('Actual total cycles: %d\n', actualTotal);

    error('Cycle contribution consistency check failed.');
end

% -----------------------------------------------------------
% Apply the selected shift and update the analysis results.
% -----------------------------------------------------------

optimizedShifts(row, col) = chosenShift;

cycleCounts = candidateCounts{chosenIndex};

edgeContribution = candidateContributions{chosenIndex};

totalCycles = actualTotal;



        % -----------------------------------------------------------
        % Record optimization history
        % -----------------------------------------------------------

        info.iterations = info.iterations + 1;

        info.history(end+1) = totalCycles;

        info.selectedEdges(end+1, :) = [row, col];

        info.selectedShifts(end+1, 1) = chosenShift;

        info.selectedContributions(end+1, :) = ...
            [maximumContribution, bestContribution];

        % -----------------------------------------------------------
        % Check convergence
        % -----------------------------------------------------------

        if totalCycles == 0
            info.converged = true;
            break;
        end
    end

    % ---------------------------------------------------------------
    % Final information
    % ---------------------------------------------------------------

    info.finalForbiddenCycles = totalCycles;

end
