function [H, shifts, Z, info] = makeQCLDPC( ...
    K, N, rowWeight, colWeight, minGirth, ...
    maxTopologyAttempts, maxIterations, maxEdgesPerIteration)
% MAKEQCLDPC Construct a regular QC-LDPC code using cycle-guided shifts.
%
% INPUTS:
%   K                     - Number of information bits.
%   N                     - Codeword length.
%   rowWeight             - Check-node degree in the base matrix.
%   colWeight             - Variable-node degree in the base matrix.
%   minGirth              - Required minimum Tanner-graph girth.
%   maxTopologyAttempts   - Number of protograph attempts per Z.
%                           Default: 20.
%   maxIterations         - Maximum accepted shift updates.
%                           Default: 100.
%   maxEdgesPerIteration  - Number of high-contribution edges tested.
%                           Default: 5.
%
% OUTPUTS:
%   H       - Sparse lifted parity-check matrix.
%   shifts  - Base shift matrix. -1 denotes an absent block.
%   Z       - Selected lifting factor.
%   info    - Construction statistics.
%
% REQUIREMENTS:
%   1. M = N-K must be a positive integer.
%   2. M*rowWeight must equal N*colWeight.
%   3. Z must divide both M and N.
%   4. The resulting matrix must have no cycles shorter than minGirth.
%   5. H must have full row rank over GF(2).
%
% IMPORTANT:
%   This is a bounded randomized search with greedy shift optimization.
%   It does not guarantee that a valid matrix will be found, even if one
%   exists. Failure is reported explicitly.

    if nargin < 6 || isempty(maxTopologyAttempts)
        maxTopologyAttempts = 20;
    end

    if nargin < 7 || isempty(maxIterations)
        maxIterations = 100;
    end

    if nargin < 8 || isempty(maxEdgesPerIteration)
        maxEdgesPerIteration = 5;
    end

    validateattributes(K, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});
    validateattributes(N, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});
    validateattributes(rowWeight, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});
    validateattributes(colWeight, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite'});
    validateattributes(minGirth, {'numeric'}, ...
        {'scalar', 'integer', '>=', 4, 'finite'});

    if mod(minGirth, 2) ~= 0
        error('minGirth must be even.');
    end

    if K >= N
        error('K must be smaller than N.');
    end

    M = N - K;

    % Check regular degree consistency.
    if M * rowWeight ~= N * colWeight
        error(['Inconsistent degree parameters: ', ...
            '(N-K)*rowWeight must equal N*colWeight.']);
    end

    % The lifting factor must divide both dimensions.
    commonDivisor = gcd(M, N);
    candidateZ = getDivisors(commonDivisor);
    candidateZ = sort(candidateZ, 'descend');

    % Initialize outputs.
    H = [];
    shifts = [];
    Z = [];
    info = struct();

    info.success = false;
    info.message = '';
    info.topologyAttempts = 0;
    info.selectedZ = [];
    info.optimizerInfo = [];
    info.finalCycleCounts = [];
    info.finalEdgeContribution = [];
    info.finalEdgeContributionByLength = [];

    % Try lifting factors from largest to smallest.
    for zIndex = 1:numel(candidateZ)

        currentZ = candidateZ(zIndex);

        baseRows = M / currentZ;
        baseCols = N / currentZ;

        % A simple base graph cannot have a degree larger than
        % the number of nodes on the opposite side.
        if rowWeight > baseCols || colWeight > baseRows
            continue;
        end

        fprintf('\nTrying lifting factor Z = %d\n', currentZ);

        for attempt = 1:maxTopologyAttempts

            info.topologyAttempts = info.topologyAttempts + 1;

            % Generate a regular simple bipartite protograph.
            baseMatrix = generateRegularProtograph( ...
                baseRows, baseCols, rowWeight, colWeight);

            if isempty(baseMatrix)
                continue;
            end

            % Assign an initial random shift to every present block.
            currentShifts = -ones(baseRows, baseCols);
            currentShifts(baseMatrix == 1) = ...
                randi([0, currentZ-1], sum(baseMatrix(:)), 1);

            % Optimize the shifts.
            [currentShifts, optimizerInfo] = optimizeQCShifts( ...
                currentShifts, currentZ, minGirth, ...
                maxIterations, maxEdgesPerIteration);

                
                % Independently verify the final cycle condition.
if minGirth == 4

    finalCounts = zeros(1, minGirth);
    finalTotal = 0;

    finalEdgeContribution = zeros(size(currentShifts));

    finalEdgeContributionByLength = ...
        zeros(size(currentShifts,1), ...
              size(currentShifts,2), minGirth);

else

    [finalCounts, finalEdgeContribution, finalTotal, ...
        finalEdgeContributionByLength] = analyzeQCCycles( ...
        currentShifts, currentZ, minGirth-2, true);
end



            % Reject any matrix containing forbidden cycles.
            if finalTotal ~= 0
                continue;
            end

            % Construct the lifted parity-check matrix.
            candidateH = liftQCMatrix(currentShifts, currentZ);

            % Check full row rank over GF(2).
            if rankGF2(candidateH) ~= size(candidateH, 1)
                continue;
            end

            % Successful construction.
            H = candidateH;
            shifts = currentShifts;
            Z = currentZ;

            info.success = true;
            info.message = 'Valid QC-LDPC matrix constructed.';
            info.selectedZ = currentZ;
            info.optimizerInfo = optimizerInfo;
            info.finalCycleCounts = finalCounts;
            info.topologyAttemptForSelectedZ = attempt;
            info.finalEdgeContribution = finalEdgeContribution;

info.finalEdgeContributionByLength = ...
    finalEdgeContributionByLength;


            fprintf('Valid QC-LDPC matrix found.\n');
            fprintf('Lifting factor: %d\n', Z);
            fprintf('Base matrix size: %d x %d\n', ...
                size(shifts,1), size(shifts,2));
            fprintf('Parity-check matrix size: %d x %d\n', ...
                size(H,1), size(H,2));

            return;
        end
    end

    % No valid matrix was found within the search limits.
    info.message = ['No valid matrix found within the configured ', ...
        'search limits. Increase topology attempts or change the ', ...
        'construction parameters.'];

    error('makeQCLDPC:ConstructionFailed', '%s', info.message);
end


% ========================================================================
% Generate a regular simple bipartite protograph.
% ========================================================================
function baseMatrix = generateRegularProtograph( ...
    numRows, numCols, rowWeight, colWeight)

    baseMatrix = [];

    if numRows * rowWeight ~= numCols * colWeight
        return;
    end

    numEdges = numRows * rowWeight;

    % Randomized configuration-model construction.
    % Retry if parallel edges are generated.
    maxAttempts = 500;

    rowStubs = repelem(1:numRows, rowWeight);
    colStubs = repelem(1:numCols, colWeight);

    for attempt = 1:maxAttempts

        shuffledCols = colStubs(randperm(numEdges));

        linearIndices = sub2ind( ...
            [numRows, numCols], rowStubs, shuffledCols);

        % A simple protograph cannot contain parallel edges.
        if numel(unique(linearIndices)) ~= numEdges
            continue;
        end

        baseMatrix = zeros(numRows, numCols);
        baseMatrix(linearIndices) = 1;

        % Verify the requested degrees.
        if all(sum(baseMatrix, 2) == rowWeight) && ...
                all(sum(baseMatrix, 1) == colWeight)
            return;
        end
    end
end


% ========================================================================
% Lift a protograph into a sparse QC parity-check matrix.
% ========================================================================

function H = liftQCMatrix(shifts, Z)
% LIFTQCMATRIX Construct the sparse QC-LDPC parity-check matrix.
%
% shifts(i,j) = -1 means that the block is absent.
% Otherwise, shifts(i,j) must be in [0,Z-1].

    [baseRows, baseCols] = size(shifts);

    numRows = baseRows * Z;
    numCols = baseCols * Z;

    % Count only present circulant blocks.
    % IMPORTANT: nnz(shifts) would incorrectly count -1 entries.
    numPresentBlocks = nnz(shifts >= 0);
    numEdges = numPresentBlocks * Z;

    rowIndices = zeros(numEdges, 1);
    colIndices = zeros(numEdges, 1);

    pointer = 1;

    for i = 1:baseRows
        for j = 1:baseCols

            s = shifts(i,j);

            % Skip absent blocks.
            if s == -1
                continue;
            end

            for r = 0:Z-1

                row = (i-1)*Z + r + 1;
                col = (j-1)*Z + mod(r+s, Z) + 1;

                rowIndices(pointer) = row;
                colIndices(pointer) = col;

                pointer = pointer + 1;
            end
        end
    end

    % Verify that the allocated arrays were filled correctly.
    if pointer ~= numEdges + 1
        error('liftQCMatrix:EdgeCountMismatch', ...
            'Expected %d edges but generated %d.', ...
            numEdges, pointer-1);
    end

    H = sparse(rowIndices, colIndices, ...
        ones(numEdges,1), numRows, numCols);
end



% ========================================================================
% Calculate matrix rank over GF(2).
% ========================================================================
function matrixRank = rankGF2(H)

    A = logical(full(H));
    [numRows, numCols] = size(A);

    pivotRow = 1;
    matrixRank = 0;

    for col = 1:numCols

        if pivotRow > numRows
            break;
        end

        % Find a pivot in the current column.
        relativePivot = find(A(pivotRow:end, col), 1);

        if isempty(relativePivot)
            continue;
        end

        actualPivot = pivotRow + relativePivot - 1;

        % Swap rows if necessary.
        if actualPivot ~= pivotRow
            temp = A(pivotRow,:);
            A(pivotRow,:) = A(actualPivot,:);
            A(actualPivot,:) = temp;
        end

        % Eliminate all other ones in this pivot column.
        for r = 1:numRows

            if r ~= pivotRow && A(r,col)
                A(r,:) = xor(A(r,:), A(pivotRow,:));
            end
        end

        matrixRank = matrixRank + 1;
        pivotRow = pivotRow + 1;
    end
end


% ========================================================================
% Return all positive divisors of an integer.
% ========================================================================
function d = getDivisors(n)

    d = [];

    for k = 1:n
        if mod(n,k) == 0
            d(end+1) = k;
        end
    end
end
