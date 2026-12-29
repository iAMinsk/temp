function [cycleCounts, totalCycles] = countQCCycles( ...
    shifts, Z, maxCycleLength)
% COUNTQCCYCLES Count simple cycles in a lifted QC-LDPC Tanner graph.
%
% INPUTS:
%   shifts          - Base shift matrix. -1 means no circulant block.
%                     Valid shifts are integers in [0,Z-1].
%   Z               - Lifting factor.
%   maxCycleLength  - Maximum even cycle length to examine.
%
% OUTPUTS:
%   cycleCounts     - Row vector. cycleCounts(L+1) is the number of
%                     distinct simple cycles of length L.
%   totalCycles     - Total number of detected cycles.
%
% NOTES:
%   - Counts simple cycles, not merely closed walks.
%   - Counts each undirected cycle once.
%   - Uses the same smallest-node starting rule and reverse-direction
%     suppression as analyzeQCCycles.
%   - Does not calculate protograph-edge contributions.
%
% This function is intended for fast candidate evaluation in
% optimizeQCShifts, where only the cycle count is required.

    % ================================================================
    % Input validation
    % ================================================================

    validateattributes(Z, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});

    validateattributes(maxCycleLength, {'numeric'}, ...
        {'scalar', 'integer', '>=', 4, 'finite'});

    if mod(maxCycleLength, 2) ~= 0
        error('maxCycleLength must be even.');
    end

    [baseRows, baseCols] = size(shifts);

    if any(shifts(:) < -1) || any(shifts(:) >= Z) || ...
            any(shifts(:) ~= fix(shifts(:)))
        error('Invalid shift value. Use -1 or an integer in [0,Z-1].');
    end

    % ================================================================
    % Construct the lifted Tanner graph
    % ================================================================

    numChecks = baseRows * Z;
    numVars = baseCols * Z;
    numNodes = numChecks + numVars;

    % Adjacency list for every lifted Tanner-graph node.
    adjacency = cell(numNodes, 1);

    for i = 1:baseRows
        for j = 1:baseCols

            s = shifts(i,j);

            if s == -1
                continue;
            end

            for r = 0:Z-1

                checkNode = (i-1)*Z + r + 1;

                % Circulant convention:
                % H(r, mod(r+s,Z)) = 1.
                v = mod(r+s, Z);

                variableNode = numChecks + (j-1)*Z + v + 1;

                adjacency{checkNode}(end+1) = variableNode;
                adjacency{variableNode}(end+1) = checkNode;

            end
        end
    end

    % ================================================================
    % Initialize cycle-counting variables
    % ================================================================

    cycleCounts = zeros(1, maxCycleLength + 1);
    totalCycles = 0;

    visited = false(numNodes, 1);

    % Store the current DFS path.
    pathNodes = zeros(maxCycleLength + 1, 1);

    % ================================================================
    % Start DFS from every check node
    % ================================================================

    for startNode = 1:numChecks

        visited(startNode) = true;
        pathNodes(1) = startNode;

        searchCycles(startNode, 1, startNode);

        visited(startNode) = false;

    end

    % ================================================================
    % Nested depth-first search
    % ================================================================

    function searchCycles(currentNode, depth, startNode)

        if depth >= maxCycleLength
            return;
        end

        neighbors = adjacency{currentNode};

        for edgeIndex = 1:numel(neighbors)

            nextNode = neighbors(edgeIndex);

            % --------------------------------------------------------
            % Check whether the current path closes a cycle.
            % --------------------------------------------------------

            if nextNode == startNode

                newLength = depth + 1;

                if newLength >= 4 && mod(newLength, 2) == 0

                    % Suppress reverse-direction duplicates.
                    if pathNodes(2) < currentNode

                        cycleCounts(newLength + 1) = ...
                            cycleCounts(newLength + 1) + 1;

                        totalCycles = totalCycles + 1;

                    end
                end

                continue;
            end

            % --------------------------------------------------------
            % Enforce the smallest-node starting rule.
            % --------------------------------------------------------

            if nextNode < startNode
                continue;
            end

            % --------------------------------------------------------
            % A simple cycle cannot revisit a node.
            % --------------------------------------------------------

            if visited(nextNode)
                continue;
            end

            if depth + 1 >= maxCycleLength
                continue;
            end

            % --------------------------------------------------------
            % Extend the current DFS path.
            % --------------------------------------------------------

            visited(nextNode) = true;
            pathNodes(depth + 2) = nextNode;

            searchCycles(nextNode, depth + 1, startNode);

            visited(nextNode) = false;

        end
    end
end
