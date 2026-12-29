function [cycleCounts, edgeContribution, totalCycles, ...
    edgeContributionByLength] = analyzeQCCycles( ...
    shifts, Z, maxCycleLength, computeContributions)
% ANALYZEQCCYCLES
% Count simple cycles in a QC-LDPC Tanner graph using protograph
% traversal and modular shift accumulation.
%
% This implementation does not construct the lifted Tanner graph.
%
% INPUTS:
%   shifts              - Protograph shift matrix.
%                         -1 denotes an absent circulant block.
%                         Other entries must be in [0,Z-1].
%
%   Z                   - Lifting factor.
%
%   maxCycleLength      - Maximum even cycle length to examine.
%
%   computeContributions - Optional logical flag.
%                          true (default): calculate edge contributions.
%                          false: calculate cycle counts only.
%
% OUTPUTS:
%   cycleCounts:
%       cycleCounts(L+1) gives the number of distinct simple lifted
%       cycles of length L.
%
%   edgeContribution:
%       Number of detected cycles containing each protograph entry.
%
%   totalCycles:
%       Total number of detected simple lifted cycles.
%
%   edgeContributionByLength:
%       edgeContributionByLength(i,j,L+1) gives the number of
%       length-L cycles containing protograph entry (i,j).
%
% ALGORITHM:
%   - Enumerate protograph paths with modular phase accumulation.
%   - Fix the starting lifting phase to zero.
%   - Enforce simplicity using (base node, lifting phase).
%   - Canonicalize cycle representations to remove duplicates.
%   - Account for rotational symmetry to obtain actual lifted counts.
%
% IMPORTANT:
%   This is an exact cycle counter up to maxCycleLength.
%   Its performance depends on the number of protograph paths.

    % ---------------------------------------------------------------
    % Input validation
    % ---------------------------------------------------------------

    validateattributes(Z, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});

    validateattributes(maxCycleLength, {'numeric'}, ...
        {'scalar', 'integer', '>=', 4, 'finite'});

    if mod(maxCycleLength, 2) ~= 0
        error('maxCycleLength must be even.');
    end

    if nargin < 4 || isempty(computeContributions)
        computeContributions = true;
    end

    validateattributes(computeContributions, {'logical'}, ...
        {'scalar'});

    [baseRows, baseCols] = size(shifts);

    if any(shifts(:) < -1) || ...
       any(shifts(:) >= Z) || ...
       any(shifts(:) ~= fix(shifts(:)))

        error('Invalid shift value. Use -1 or an integer in [0,Z-1].');
    end

    % ---------------------------------------------------------------
    % Build protograph adjacency information.
    %
    % Base check nodes:    1 ... baseRows
    % Base variable nodes: baseRows+1 ... baseRows+baseCols
    %
    % Check -> variable: +shift
    % Variable -> check: -shift
    % ---------------------------------------------------------------

    numBaseNodes = baseRows + baseCols;

    neighbors = cell(numBaseNodes, 1);
    phaseDelta = cell(numBaseNodes, 1);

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

            % Check-to-variable traversal.
            neighbors{checkNode}(end+1) = variableNode;
            phaseDelta{checkNode}(end+1) = s;

            edgeRows{checkNode}(end+1) = i;
            edgeCols{checkNode}(end+1) = j;

            % Variable-to-check traversal.
            neighbors{variableNode}(end+1) = checkNode;
            phaseDelta{variableNode}(end+1) = -s;

            edgeRows{variableNode}(end+1) = i;
            edgeCols{variableNode}(end+1) = j;
        end
    end

    % ---------------------------------------------------------------
    % Initialize outputs
    % ---------------------------------------------------------------

    cycleCounts = zeros(1, maxCycleLength + 1);

    totalCycles = 0;

    edgeContribution = zeros(baseRows, baseCols);

    if computeContributions
        edgeContributionByLength = ...
            zeros(baseRows, baseCols, maxCycleLength + 1);
    else
        edgeContributionByLength = [];
    end

    % ---------------------------------------------------------------
    % DFS state
    % ---------------------------------------------------------------

    % The path contains base-node indices and their lifting phases.
    pathNodes = zeros(maxCycleLength, 1);
    pathPhases = zeros(maxCycleLength, 1);

    % Store the protograph entry associated with each path edge.
    pathBlockRows = zeros(maxCycleLength, 1);
    pathBlockCols = zeros(maxCycleLength, 1);

    % Visited lifted-node states.
    % State (node,phase) maps to:
    % (node-1)*Z + phase + 1
    visited = false(numBaseNodes * Z, 1);

    % Canonical cycle keys prevent duplicate counting.
    seenCycles = containers.Map( ...
        'KeyType', 'char', 'ValueType', 'logical');

    % ---------------------------------------------------------------
    % Start from each base check node at phase zero.
    %
    % This removes the need to repeat the same search for all Z
    % equivalent starting phases.
    % ---------------------------------------------------------------

    for startNode = 1:baseRows

        startPhase = 0;

        startState = (startNode - 1)*Z + startPhase + 1;

        visited(startState) = true;

        pathNodes(1) = startNode;
        pathPhases(1) = startPhase;

        searchCycles(startNode, startPhase, 0, startNode);

        visited(startState) = false;
    end

    % ---------------------------------------------------------------
    % Aggregate cycle contributions across lengths.
    % ---------------------------------------------------------------

    if computeContributions
        edgeContribution = sum(edgeContributionByLength, 3);
    end

    % =================================================================
    % Nested DFS
    % =================================================================

    function searchCycles(currentNode, currentPhase, depth, startNode)

        if depth >= maxCycleLength
            return;
        end

        currentNeighbors = neighbors{currentNode};
        currentDeltas = phaseDelta{currentNode};

        currentEdgeRows = edgeRows{currentNode};
        currentEdgeCols = edgeCols{currentNode};

        for edgeIndex = 1:numel(currentNeighbors)

            nextNode = currentNeighbors(edgeIndex);

            nextPhase = mod( ...
                currentPhase + currentDeltas(edgeIndex), Z);

            newLength = depth + 1;

            % -------------------------------------------------------
            % Check whether the path closes at its starting lifted node.
            % -------------------------------------------------------

            if nextNode == startNode && nextPhase == 0

                if newLength < 4 || mod(newLength, 2) ~= 0
                    continue;
                end

                % The cycle currently contains newLength distinct
                % lifted nodes, with the closing node omitted.
                cycleNodes = pathNodes(1:newLength);
                cyclePhases = pathPhases(1:newLength);

                % Find the canonical representation of this cycle.
                canonicalSequence = getCanonicalSequence( ...
                    cycleNodes, cyclePhases, Z);

                cycleKey = sprintf('%d,', canonicalSequence);

                % Reject duplicate representations.
                if isKey(seenCycles, cycleKey)
                    continue;
                end

                seenCycles(cycleKey) = true;

                % ---------------------------------------------------
                % Determine the number of distinct cycles generated
                % by global cyclic translations of this representative.
                % ---------------------------------------------------

                multiplicity = getOrbitMultiplicity( ...
                    cycleNodes, cyclePhases, Z);

                cycleCounts(newLength + 1) = ...
                    cycleCounts(newLength + 1) + multiplicity;

                totalCycles = totalCycles + multiplicity;

                % ---------------------------------------------------
                % Calculate protograph edge contributions.
                % Each protograph position is counted once per cycle.
                % ---------------------------------------------------

                if computeContributions

                    cycleBlockRows = pathBlockRows(1:depth);
                    cycleBlockCols = pathBlockCols(1:depth);

                    % Include the closing edge.
                    cycleBlockRows(end+1) = currentEdgeRows(edgeIndex);
                    cycleBlockCols(end+1) = currentEdgeCols(edgeIndex);

                    cycleBlocks = unique( ...
                        [cycleBlockRows(:), cycleBlockCols(:)], 'rows');

                    for p = 1:size(cycleBlocks, 1)

                        blockRow = cycleBlocks(p, 1);
                        blockCol = cycleBlocks(p, 2);

                        edgeContributionByLength( ...
                            blockRow, blockCol, newLength + 1) = ...
                            edgeContributionByLength( ...
                            blockRow, blockCol, newLength + 1) ...
                            + multiplicity;
                    end
                end

                continue;
            end

            % -------------------------------------------------------
            % Enforce simple lifted-cycle condition.
            %
            % A repeated protograph node is allowed if its lifting
            % phase differs. A repeated lifted node is not allowed.
            % -------------------------------------------------------

            nextState = (nextNode - 1)*Z + nextPhase + 1;

            if visited(nextState)
                continue;
            end

            if newLength >= maxCycleLength
                continue;
            end

            % -------------------------------------------------------
            % Extend the path.
            % -------------------------------------------------------

            visited(nextState) = true;

            pathNodes(newLength + 1) = nextNode;
            pathPhases(newLength + 1) = nextPhase;

            pathBlockRows(newLength) = currentEdgeRows(edgeIndex);
            pathBlockCols(newLength) = currentEdgeCols(edgeIndex);

            searchCycles(nextNode, nextPhase, newLength, startNode);

            visited(nextState) = false;
        end
    end

    % =================================================================
    % Canonical cycle representation
    % =================================================================

    function canonical = getCanonicalSequence(nodes, phases, liftingFactor)

        L = numel(nodes);

        canonical = [];

        % A cycle is bipartite. Only check-node positions are
        % considered as possible starting positions.
        checkPositions = 1:2:L;

        for direction = [1, -1]

            for startPosition = checkPositions

                indices = mod( ...
                    (startPosition - 1) + direction*(0:L-1), L) + 1;

                rotatedNodes = nodes(indices);
                rotatedPhases = phases(indices);

                % Normalize the phase of the first node to zero.
                normalizedPhases = mod( ...
                    rotatedPhases - rotatedPhases(1), liftingFactor);

                candidate = zeros(1, 2*L);

                candidate(1:2:end) = rotatedNodes;
                candidate(2:2:end) = normalizedPhases;

                if isempty(canonical) || ...
                        lexicographicallySmaller(candidate, canonical)

                    canonical = candidate;
                end
            end
        end
    end

    % =================================================================
    % Lexicographic comparison
    % =================================================================

    function result = lexicographicallySmaller(a, b)

        result = false;

        for q = 1:numel(a)

            if a(q) < b(q)
                result = true;
                return;
            elseif a(q) > b(q)
                return;
            end
        end
    end

    % =================================================================
    % Rotational orbit multiplicity
    %
    % A representative may have rotational symmetry. Therefore,
    % its number of distinct lifted translations is not always Z.
    %
    % Calculate the number of translations preserving its complete
    % lifted edge set, then return Z divided by that stabilizer size.
    % =================================================================

    function multiplicity = getOrbitMultiplicity(nodes, phases, liftingFactor)

        L = numel(nodes);

        baseEdges = zeros(L, 2);

        for q = 1:L

            next = mod(q, L) + 1;

            node1 = (nodes(q) - 1)*liftingFactor + phases(q) + 1;

            node2 = (nodes(next) - 1)*liftingFactor + phases(next) + 1;

            baseEdges(q,:) = sort([node1, node2]);
        end

        baseEdges = sortrows(baseEdges);

        stabilizerSize = 0;

        for translation = 0:liftingFactor-1

            translatedEdges = zeros(L, 2);

            for q = 1:L

                next = mod(q, L) + 1;

                phase1 = mod(phases(q) + translation, liftingFactor);
                phase2 = mod(phases(next) + translation, liftingFactor);

                node1 = (nodes(q) - 1)*liftingFactor + phase1 + 1;

                node2 = (nodes(next) - 1)*liftingFactor + phase2 + 1;

                translatedEdges(q,:) = sort([node1, node2]);
            end

            translatedEdges = sortrows(translatedEdges);

            if isequal(translatedEdges, baseEdges)
                stabilizerSize = stabilizerSize + 1;
            end
        end

        multiplicity = liftingFactor / stabilizerSize;

        if abs(multiplicity - round(multiplicity)) > 1e-10
            error('Invalid rotational orbit multiplicity.');
        end

        multiplicity = round(multiplicity);
    end
end
