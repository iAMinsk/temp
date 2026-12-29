function [optimizedShifts, info] = optimizeQCShifts( ...
    shifts, Z, minGirth, maxIterations, maxEdgesPerIteration)
% OPTIMIZEQCSHIFTS Greedy cycle-guided optimization of QC-LDPC shifts.
%
% INPUTS:
%   shifts                 - Initial protograph shift matrix.
%   Z                      - Lifting factor.
%   minGirth               - Required minimum girth.
%   maxIterations          - Maximum number of accepted shift updates.
%   maxEdgesPerIteration   - Number of highest-contribution edges tested.
%
% OUTPUTS:
%   optimizedShifts - Optimized shift matrix.
%   info            - Optimization statistics and final status.
%
% ALGORITHM:
%   1. Analyze the initial shifts, including edge contributions.
%   2. Rank protograph edges by their cycle contributions.
%   3. Test alternative shifts for selected edges using cycle counting only.
%   4. Apply the single change giving the largest strict reduction.
%   5. Calculate edge contributions only after accepting an update.
%   6. Repeat until no forbidden cycles remain or no improvement exists.
%
% No cycle-length weighting is used.

    % ================================================================
    % Default parameters
    % ================================================================

    if nargin < 4 || isempty(maxIterations)
        maxIterations = 100;
    end

    if nargin < 5 || isempty(maxEdgesPerIteration)
        maxEdgesPerIteration = 5;
    end

    % ================================================================
    % Input validation
    % ================================================================

    validateattributes(Z, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});

    validateattributes(minGirth, {'numeric'}, ...
        {'scalar', 'integer', '>=', 4, 'finite'});

    validateattributes(maxIterations, {'numeric'}, ...
        {'scalar', 'integer', 'nonnegative', 'finite'});

    validateattributes(maxEdgesPerIteration, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});

    if mod(minGirth, 2) ~= 0
        error('minGirth must be even.');
    end

    optimizedShifts = shifts;

    % ================================================================
    % Initialize output information
    % ================================================================

    info = struct();

    info.initialForbiddenCycles = 0;
    info.finalForbiddenCycles = 0;
    info.iterations = 0;
    info.converged = false;
    info.localMinimumReached = false;
    info.history = [];

    % A target girth of 4 imposes no forbidden cycle lengths.
    if minGirth == 4

        info.converged = true;
        return;

    end

    maxCycleLength = minGirth - 2;

    % ================================================================
    % Initial analysis
    % ================================================================
    % We need edge contributions to determine which protograph edges
    % should be tested. Therefore, the full analysis is performed here.

    [cycleCounts, edgeContribution, totalCycles] = ...
        analyzeQCCycles(optimizedShifts, Z, maxCycleLength);

    info.initialForbiddenCycles = totalCycles;
    info.history(end+1) = totalCycles;

    if totalCycles == 0

        info.finalForbiddenCycles = 0;
        info.converged = true;
        return;

    end

    % ================================================================
    % Main optimization loop
    % ================================================================

    for iteration = 1:maxIterations

        % ------------------------------------------------------------
        % Rank present edges by their cycle contributions.
        % ------------------------------------------------------------

        validEdges = find(optimizedShifts >= 0);
        contributions = edgeContribution(validEdges);

        [sortedContributions, order] = sort( ...
            contributions, 'descend');

        % Ignore edges that do not participate in forbidden cycles.
        positiveCount = sum(sortedContributions > 0);

        if positiveCount == 0
            break;
        end

        numberToTest = min(maxEdgesPerIteration, positiveCount);

        selectedEdges = validEdges(order(1:numberToTest));

        % ------------------------------------------------------------
        % Initialize the best candidate.
        % ------------------------------------------------------------

        bestTotal = totalCycles;
        bestShifts = optimizedShifts;
        improvementFound = false;

        % ------------------------------------------------------------
        % Evaluate alternative shifts.
        % IMPORTANT: Only count cycles here. Do not calculate
        % edge contributions for every candidate.
        % ------------------------------------------------------------

        for selectedIndex = 1:numel(selectedEdges)

            [row, col] = ind2sub( ...
                size(optimizedShifts), selectedEdges(selectedIndex));

            oldShift = optimizedShifts(row, col);

            for candidateShift = 0:Z-1

                if candidateShift == oldShift
                    continue;
                end

                candidateShifts = optimizedShifts;
                candidateShifts(row, col) = candidateShift;

                % Fast evaluation: cycle counts only.
                [~, candidateTotal] = countQCCycles( ...
                    candidateShifts, Z, maxCycleLength);

                % Accept only strict improvements.
                if candidateTotal < bestTotal

                    bestTotal = candidateTotal;
                    bestShifts = candidateShifts;
                    improvementFound = true;

                end
            end
        end

        % ------------------------------------------------------------
        % No tested shift can improve the current solution.
        % ------------------------------------------------------------

        if ~improvementFound

            info.localMinimumReached = true;
            break;

        end

        % ------------------------------------------------------------
        % Apply the best update.
        % Calculate edge contributions only once for the selected
        % candidate, rather than for every candidate tested above.
        % ------------------------------------------------------------

        optimizedShifts = bestShifts;

        [cycleCounts, edgeContribution, totalCycles] = ...
            analyzeQCCycles(optimizedShifts, Z, maxCycleLength);

        % Verify consistency between the two analysis functions.
        if totalCycles ~= bestTotal
            error('optimizeQCShifts:CycleCountMismatch', ...
                ['countQCCycles and analyzeQCCycles returned ', ...
                 'different cycle counts.']);
        end

        info.iterations = info.iterations + 1;
        info.history(end+1) = totalCycles;

        % ------------------------------------------------------------
        % Check convergence.
        % ------------------------------------------------------------

        if totalCycles == 0

            info.converged = true;
            break;

        end
    end

    info.finalForbiddenCycles = totalCycles;

end
