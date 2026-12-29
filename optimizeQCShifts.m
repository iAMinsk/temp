function [optimizedShifts, info] = optimizeQCShifts( ...
    shifts, Z, minGirth, maxIterations, maxEdgesPerIteration)
% OPTIMIZEQCSHIFTS Greedy cycle-guided optimization of QC-LDPC shifts.
%
% INPUTS:
%   shifts                 - Initial protograph shift matrix.
%   Z                      - Lifting factor.
%   minGirth               - Required minimum girth.
%   maxIterations          - Maximum number of accepted shift updates.
%                            Default: 100.
%   maxEdgesPerIteration   - Number of highest-contribution edges examined
%                            in each iteration. Default: 5.
%
% OUTPUTS:
%   optimizedShifts - Optimized shift matrix.
%   info            - Optimization statistics and final status.
%
% ALGORITHM:
%   1. Count all simple cycles shorter than minGirth.
%   2. Rank protograph edges by their cycle contributions.
%   3. Select the highest-contribution edges.
%   4. Test every alternative shift for each selected edge.
%   5. Apply the single change that gives the largest strict reduction
%      in the total number of forbidden cycles.
%   6. Repeat until no forbidden cycles remain or no improvement exists.
%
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

    [cycleCounts, edgeContribution, totalCycles] = ...
        analyzeQCCycles(optimizedShifts, Z, maxCycleLength);

    info.initialForbiddenCycles = totalCycles;
    info.history(end+1) = totalCycles;

    if totalCycles == 0
        info.finalForbiddenCycles = 0;
        info.converged = true;
        return;
    end

    % Main optimization loop.
    for iteration = 1:maxIterations

        % Rank present edges by their contribution to forbidden cycles.
        validEdges = find(optimizedShifts >= 0);
        contributions = edgeContribution(validEdges);

        [sortedContributions, order] = sort( ...
            contributions, 'descend');

        % Ignore edges that do not participate in any forbidden cycle.
        positiveCount = sum(sortedContributions > 0);

        if positiveCount == 0
            break;
        end

        numberToTest = min(maxEdgesPerIteration, positiveCount);
        selectedEdges = validEdges(order(1:numberToTest));

        bestTotal = totalCycles;
        bestShifts = optimizedShifts;
        bestCounts = cycleCounts;
        bestContribution = edgeContribution;
        improvementFound = false;

        % Evaluate every alternative shift for selected edges.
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

                [candidateCounts, candidateContribution, ...
                    candidateTotal] = analyzeQCCycles( ...
                    candidateShifts, Z, maxCycleLength);

                % Accept only strict improvements.
                if candidateTotal < bestTotal

                    bestTotal = candidateTotal;
                    bestShifts = candidateShifts;
                    bestCounts = candidateCounts;
                    bestContribution = candidateContribution;
                    improvementFound = true;
                end
            end
        end

        % No tested shift can improve the current solution.
        if ~improvementFound
            info.localMinimumReached = true;
            break;
        end

        % Apply the best update found in this iteration.
        optimizedShifts = bestShifts;
        cycleCounts = bestCounts;
        edgeContribution = bestContribution;
        totalCycles = bestTotal;

        info.iterations = info.iterations + 1;
        info.history(end+1) = totalCycles;

        if totalCycles == 0
            info.converged = true;
            break;
        end
    end

    info.finalForbiddenCycles = totalCycles;
end
