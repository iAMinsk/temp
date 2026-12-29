function [cycleCounts, edgeContribution, totalCycles, ...
    edgeContributionByLength] = analyzeQCCycles( ...
    shifts, Z, maxCycleLength, computeContributions)
% ANALYZEQCCYCLES Analyze simple cycles using protograph shifts.
%
% INPUTS:
%   shifts              - Protograph shift matrix (-1 = absent block).
%   Z                   - Lifting factor.
%   maxCycleLength      - Maximum even cycle length to examine.
%   computeContributions- Whether to calculate edge contributions.
%                         Default: true.
%
% OUTPUTS:
%   cycleCounts         - cycleCounts(L+1) = number of length-L cycles.
%   edgeContribution    - Total contribution of each protograph edge.
%   totalCycles         - Total number of detected simple cycles.
%   edgeContributionByLength
%                       - 3-D array. Entry (i,j,L+1) counts the
%                         length-L cycles containing protograph edge (i,j).
%
% METHOD:
%   Uses protograph adjacency and signed shift accumulation.
%   A path closes in the lifted graph when its accumulated shift
%   is zero modulo Z.
%
%   Visited lifted nodes are tracked to ensure that only SIMPLE
%   cycles are counted, not arbitrary closed walks.
%
%   Each undirected lifted cycle is counted exactly once.
%
% NOTES:
%   A protograph edge is counted at most once per detected cycle,
%   even if that cycle uses the same protograph position more than once.

    if nargin < 4 || isempty(computeContributions)
        computeContributions = true;
    end

    validateattributes(Z, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});

    validateattributes(maxCycleLength, {'numeric'}, ...
        {'scalar', 'integer', '>=', 4, 'finite'});

    if mod(maxCycleLength, 2) ~= 0
        error('maxCycleLength must be even.');
    end

    if ~isscalar(computeContributions) || ...
            ~islogical(computeContributions)
        error('computeContributions must be a logical scalar.');
    end

    [baseRows, baseCols] = size(shifts);

    if isempty(shifts) || ~isnumeric(shifts) || ~isreal(shifts) || ...
            any(~isfinite(shifts(:))) || ...
            any(shifts(:) < -1) || ...
            any(shifts(:) >= Z) || ...
            any(shifts(:) ~= fix(shifts(:)))

        error('Invalid shifts. Use -1 or integers from 0 to Z-1.');
    end

    % Number of nodes in the protograph.
    numBaseNodes = baseRows + baseCols;

    % Number of nodes in the lifted Tanner graph.
    numChecks = baseRows * Z;
    numVars = baseCols * Z;
    numLiftedNodes = numChecks + numVars;

    % -------------------------------------------------------------
    % Build protograph adjacency.
    %
    % Check-to-variable traversal: +s
    % Variable-to-check traversal: -s
    % -------------------------------------------------------------

    neighbors = cell(numBaseNodes, 1);
    edgeShifts = cell(numBaseNodes, 1);
    edgeRows = cell(numBaseNodes, 1);
    edgeCols = cell(numBaseNodes, 1);

    for i = 1:baseRows
        for j = 1:baseCols

            s = shifts(i,j);

            if s == -1
                continue;
            end

            checkNode = i;
            variableNode = baseRows + j;

            neighbors{checkNode}(end+1) = variableNode;
            edgeShifts{checkNode}(end+1) = s;
            edgeRows{checkNode}(end+1) = i;
            edgeCols{checkNode}(end+1) = j;

            neighbors{variableNode}(end+1) = checkNode;
            edgeShifts{variableNode}(end+1) = -s;
            edgeRows{variableNode}(end+1) = i;
            edgeCols{variableNode}(end+1) = j;
        end
    end

    % -------------------------------------------------------------
    % Initialize results.
    % -------------------------------------------------------------

    cycleCounts = zeros(1, maxCycleLength + 1);
    totalCycles = 0;

    edgeContribution = zeros(baseRows, baseCols);

if computeContributions
    edgeContributionByLength = zeros( ...
        baseRows, baseCols, maxCycleLength + 1);
else
    edgeContributionByLength = [];
end


    % Track visited lifted nodes, not merely protograph nodes.
    visited = false(numLiftedNodes, 1);

    pathNodes = zeros(maxCycleLength + 1, 1);

    if computeContributions
        pathBlockRows = zeros(maxCycleLength, 1);
        pathBlockCols = zeros(maxCycleLength, 1);
    end

    % -------------------------------------------------------------
    % Start from every lifted check node.
    %
    % Every cycle contains a check node. The smallest-node rule
    % ensures that each cycle has only one canonical starting node.
    % -------------------------------------------------------------

    for startNode = 1:numChecks

        startBaseNode = ceil(startNode / Z);
        startPhase = mod(startNode - 1, Z);

        visited(startNode) = true;
        pathNodes(1) = startNode;

        searchCycles(startBaseNode, startPhase, ...
            0, 0, startNode);

        visited(startNode) = false;
    end

    % -------------------------------------------------------------
    % Nested recursive search.
    % -------------------------------------------------------------

    function searchCycles(currentBaseNode, currentPhase, ...
            depth, shiftSum, startLiftedNode)

        if depth >= maxCycleLength
            return;
        end

        nodeNeighbors = neighbors{currentBaseNode};

        for edgeIndex = 1:numel(nodeNeighbors)

            nextBaseNode = nodeNeighbors(edgeIndex);

            shift = edgeShifts{currentBaseNode}(edgeIndex);

            nextShiftSum = shiftSum + shift;

            % This is the modular shift-sum condition.
            nextPhase = mod(currentPhase + shift, Z);

            % Convert the next protograph state into a lifted node ID.
            if nextBaseNode <= baseRows

                nextLiftedNode = ...
                    (nextBaseNode - 1) * Z + nextPhase + 1;

            else

                variableIndex = nextBaseNode - baseRows;

                nextLiftedNode = numChecks + ...
                    (variableIndex - 1) * Z + nextPhase + 1;
            end

            newLength = depth + 1;

            % -----------------------------------------------------
            % A return to the starting lifted node closes a cycle.
            % -----------------------------------------------------

            if nextLiftedNode == startLiftedNode

                if newLength >= 4 && mod(newLength, 2) == 0 && ...
                        mod(nextShiftSum, Z) == 0

                    % Suppress reverse-direction duplicates.
                    if pathNodes(2) < pathNodes(depth + 1)

                        cycleCounts(newLength + 1) = ...
                            cycleCounts(newLength + 1) + 1;

                        totalCycles = totalCycles + 1;

                        if computeContributions

                            closingRow = edgeRows{currentBaseNode}(edgeIndex);
                            closingCol = edgeCols{currentBaseNode}(edgeIndex);

                            cycleEdges = [ ...
                                pathBlockRows(1:depth), ...
                                pathBlockCols(1:depth)];

                            cycleEdges = [cycleEdges; ...
                                closingRow, closingCol];

                            % Count each protograph position once per cycle.
                            uniqueCycleEdges = unique(cycleEdges, 'rows');

                            for p = 1:size(uniqueCycleEdges, 1)

                                r = uniqueCycleEdges(p, 1);
                                c = uniqueCycleEdges(p, 2);

                                edgeContributionByLength(r,c, ...
                                    newLength + 1) = ...
                                    edgeContributionByLength(r,c, ...
                                    newLength + 1) + 1;
                            end
                        end
                    end
                end

                continue;
            end

            % -----------------------------------------------------
            % Enforce canonical starting node.
            % -----------------------------------------------------

            if nextLiftedNode < startLiftedNode
                continue;
            end

            % A simple cycle cannot revisit a lifted node.
            if visited(nextLiftedNode)
                continue;
            end

            if newLength >= maxCycleLength
                continue;
            end

            % -----------------------------------------------------
            % Extend the current path.
            % -----------------------------------------------------

            visited(nextLiftedNode) = true;

            pathNodes(depth + 2) = nextLiftedNode;

            if computeContributions

                pathBlockRows(depth + 1) = ...
                    edgeRows{currentBaseNode}(edgeIndex);

                pathBlockCols(depth + 1) = ...
                    edgeCols{currentBaseNode}(edgeIndex);
            end

            searchCycles(nextBaseNode, nextPhase, ...
                newLength, nextShiftSum, startLiftedNode);

            visited(nextLiftedNode) = false;
        end
    end

    % Sum contributions over all cycle lengths.
    if computeContributions
    edgeContribution = sum(edgeContributionByLength, 3);
    end
    
end
