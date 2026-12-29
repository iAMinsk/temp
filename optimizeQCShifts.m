function [optimizedShifts, info] = optimizeQCShifts( ...
    shifts, Z, minGirth, maxIterations, maxEdgesPerIteration)
% OPTIMIZEQCSHIFTS Greedy cycle-guided QC-LDPC shift optimization.
%
% Uses:
%   - Shift-sum cycle-existence prefilter.
%   - Exact simple-cycle counting.
%   - Per-protograph-edge cycle contributions.
%   - Per-edge, per-cycle-length contributions.
%
% The objective is to minimize the total number of forbidden cycles.
% No cycle-length weighting is used.

    if nargin < 4 || isempty(maxIterations)
        maxIterations = 100;
    end

    if nargin < 5 || isempty(maxEdgesPerIteration)
        maxEdgesPerIteration = 5;
    end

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

    [baseRows, baseCols] = size(shifts);

    info = struct();

    info.initialForbiddenCycles = 0;
    info.finalForbiddenCycles = 0;
    info.iterations = 0;
    info.converged = false;
    info.localMinimumReached = false;
    info.history = [];

    info.finalCycleCounts = [];
    info.finalEdgeContribution = zeros(baseRows, baseCols);
    info.finalEdgeContributionByLength = [];

    % A minimum girth of 4 imposes no forbidden cycle lengths.
    if minGirth == 4

        info.converged = true;
        info.finalCycleCounts = zeros(1, 4);
        info.finalEdgeContributionByLength = ...
            zeros(baseRows, baseCols, 4);

        return;
    end

    maxCycleLength = minGirth - 2;

    % Initial full analysis.
    [cycleCounts, edgeContribution, totalCycles, ...
        edgeContributionByLength] = analyzeQCCycles( ...
        optimizedShifts, Z, maxCycleLength, true);

    info.initialForbiddenCycles = totalCycles;
    info.history(end+1) = totalCycles;

    if totalCycles == 0

        info.finalForbiddenCycles = 0;
        info.converged = true;

        info.finalCycleCounts = cycleCounts;
        info.finalEdgeContribution = edgeContribution;
        info.finalEdgeContributionByLength = ...
            edgeContributionByLength;

        return;
    end

    % -------------------------------------------------------------
    % Main greedy optimization loop.
    % -------------------------------------------------------------

    for iteration = 1:maxIterations

        % Rank present protograph edges by their total contribution.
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

        bestTotal = totalCycles;
        bestShifts = optimizedShifts;
        improvementFound = false;

        % ---------------------------------------------------------
        % Evaluate alternative shifts.
        % ---------------------------------------------------------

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

                % Count-only analysis.
                [~, candidateTotal] = countQCCycles( ...
                    candidateShifts, Z, maxCycleLength);

                % Accept only strict improvements.
                if candidateTotal < bestTotal

                    bestTotal = candidateTotal;
                    bestShifts = candidateShifts;

                    improvementFound = true;
                end

                % Zero is the theoretical lower bound.
                if bestTotal == 0
                    break;
                end
            end

            if bestTotal == 0
                break;
            end
        end

        % No tested shift improves the current solution.
        if ~improvementFound

            info.localMinimumReached = true;
            break;
        end

        % ---------------------------------------------------------
        % Apply the best update.
        % Recalculate full contributions only once per update.
        % ---------------------------------------------------------

        optimizedShifts = bestShifts;

        [cycleCounts, edgeContribution, totalCycles, ...
            edgeContributionByLength] = analyzeQCCycles( ...
            optimizedShifts, Z, maxCycleLength, true);

        % Verify consistency with the count-only evaluation.
        if totalCycles ~= bestTotal
            error('optimizeQCShifts:CountMismatch', ...
                'Count-only and full cycle analysis disagree.');
        end

        info.iterations = info.iterations + 1;
        info.history(end+1) = totalCycles;

        if totalCycles == 0

            info.converged = true;
            break;
        end
    end

    % -------------------------------------------------------------
    % Final statistics.
    % -------------------------------------------------------------

    info.finalForbiddenCycles = totalCycles;
    info.finalCycleCounts = cycleCounts;
    info.finalEdgeContribution = edgeContribution;
    info.finalEdgeContributionByLength = edgeContributionByLength;
end
