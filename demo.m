clear;
clc;

rng(42);

K = 96;
N = 192;

rowWeight = 6;
colWeight = 3;

minGirth = 10;

[H, shifts, Z, info] = makeQCLDPC( ...
    K, N, rowWeight, colWeight, minGirth);

fprintf('\nFinal results:\n');
fprintf('Z = %d\n', Z);
fprintf('H size = %d x %d\n', size(H,1), size(H,2));
fprintf('Number of nonzero entries = %d\n', nnz(H));

disp(shifts);
disp(info);