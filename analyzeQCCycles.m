function [cycleCounts, edgeContribution, totalCycles] = analyzeQCCycles(shifts, Z, maxCycleLength)
% ANALYZEQCCYCLES Count actual simple cycles in a lifted QC-LDPC Tanner graph.
%
% INPUTS:
%   shifts          - Base shift matrix. -1 means no circulant block.
%                     Valid shifts are integers in [0, Z-1].
%   Z               - Lifting factor.
%   maxCycleLength  - Maximum even cycle length to examine.
%
% OUTPUTS: 
%   cycleCounts      - Row vector. cycleCounts(L+1) is the number of
%                      distinct simple cycles of length L.
%   edgeContribution - Matrix with the same size as shifts. Each entry
%                      counts how many detected cycles contain that block.
%   totalCycles      - Total number of detected cycles.
%
% NOTES:
%   - Counts simple cycles, not merely closed walks.
%   - Counts each undirected cycle once, regardless of starting node
%     or traversal direction.
%   - Contributions are aggregated at the protograph-block level.
%   - This function is exact up to maxCycleLength, but its runtime can
%     grow rapidly as maxCycleLength increases.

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

    % Number of check and variable nodes in the lifted graph.
    numChecks = baseRows * Z;
    numVars   = baseCols * Z;
    numNodes  = numChecks + numVars;

    % Adjacency information for the lifted Tanner graph.
    adjacency = cell(numNodes, 1);
    blockRow  = cell(numNodes, 1);
    blockCol  = cell(numNodes, 1);

    % Construct the lifted graph directly from the shift matrix.
    for i = 1:baseRows
        for j = 1:baseCols

            s = shifts(i,j);

            if s == -1
                continue;
            end

            for r = 0:Z-1

                checkNode = i*Z - Z + r + 1;

                % Circulant convention:
                % H(r, mod(r+s,Z)) = 1.
                v = mod(r + s, Z);
                variableNode = numChecks + (j-1)*Z + v + 1;

                adjacency{checkNode}(end+1) = variableNode;
                blockRow{checkNode}(end+1) = i;
                blockCol{checkNode}(end+1) = j;

                adjacency{variableNode}(end+1) = checkNode;
                blockRow{variableNode}(end+1) = i;
                blockCol{variableNode}(end+1) = j;
            end
        end
    end

    % Results.
    cycleCounts = zeros(1, maxCycleLength + 1);
    edgeContribution = zeros(baseRows, baseCols);
    totalCycles = 0;

    % A cycle is counted only from its smallest-numbered node.
    % Since all check nodes have smaller IDs than variable nodes,
    % every cycle is guaranteed to have a check node as its minimum.
    visited = false(numNodes, 1);
    pathNodes = zeros(maxCycleLength + 1, 1);
    pathBlockRows = zeros(maxCycleLength, 1);
    pathBlockCols = zeros(maxCycleLength, 1);

    for startNode = 1:numChecks

        visited(startNode) = true;
        pathNodes(1) = startNode;

        searchCycles(startNode, 1, startNode);

        visited(startNode) = false;
    end

    % ---------------------------------------------------------------
    % Nested depth-first search.
    % depth is the number of edges currently in the path.
    % ---------------------------------------------------------------
    function searchCycles(currentNode, depth, startNode)

        if depth >= maxCycleLength
            return;
        end

        neighbors = adjacency{currentNode};

        for edgeIndex = 1:numel(neighbors)

            nextNode = neighbors(edgeIndex);

            edgeRow = blockRow{currentNode}(edgeIndex);
            edgeCol = blockCol{currentNode}(edgeIndex);

            % A return to the start closes a cycle.
            if nextNode == startNode

                newLength = depth + 1;

                if newLength >= 4 && mod(newLength, 2) == 0

                    % Suppress reverse-direction duplicates.
                    if pathNodes(2) < currentNode

                        cycleCounts(newLength + 1) = ...
                            cycleCounts(newLength + 1) + 1;

                        totalCycles = totalCycles + 1;

                        
% Collect all protograph positions used by this cycle.
% The closing edge must also be included.
cycleEdges = [ ...
    pathBlockRows(1:depth), ...
    pathBlockCols(1:depth)];

cycleEdges = [cycleEdges; edgeRow, edgeCol];

% A simple lifted cycle can use different lifted edges
% belonging to the same protograph block.
% Count that protograph position only once per cycle.
uniqueCycleEdges = unique(cycleEdges, 'rows');

% Increment the contribution of each participating
% protograph position exactly once.
for p = 1:size(uniqueCycleEdges, 1)

    blockRow = uniqueCycleEdges(p, 1);
    blockCol = uniqueCycleEdges(p, 2);

    edgeContribution(blockRow, blockCol) = ...
        edgeContribution(blockRow, blockCol) + 1;
end

                    end
                end

                continue;
            end

            % Enforce the smallest-node starting rule.
            if nextNode < startNode
                continue;
            end

            % A simple cycle cannot revisit a node.
            if visited(nextNode)
                continue;
            end

            if depth + 1 >= maxCycleLength
                continue;
            end

            visited(nextNode) = true;
            pathNodes(depth + 2) = nextNode;
            pathBlockRows(depth + 1) = edgeRow;
            pathBlockCols(depth + 1) = edgeCol;

            searchCycles(nextNode, depth + 1, startNode);

            visited(nextNode) = false;
        end
    end
end
