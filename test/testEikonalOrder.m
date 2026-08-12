function stats = testEikonalOrder(referenceFile)
%TESTEIKONALORDER Check the first/second-order switch.
%
% The legacy reference was generated with the historical second-order path.
% This test checks that:
%   1. omitting order is exactly equivalent to order = 2;
%   2. explicit order = 2 still reproduces the legacy reference;
%   3. both first- and second-order homogeneous solutions are finite; and
%   4. second order reduces the RMS error for the supplied homogeneous case.

if nargin < 1
    referenceFile = 'legacy_eikonal_reference.mat';
end

ref = load(referenceFile, 'case1', 'case2');

default1 = solveCase(ref.case1, []);
second1 = solveCase(ref.case1, 2);
first1 = solveCase(ref.case1, 1);

default2 = solveCase(ref.case2, []);
second2 = solveCase(ref.case2, 2);

assert(isequal(default1, second1), ...
    'Default solve is not exactly identical to order = 2 for the homogeneous case.');
assert(isequal(default2, second2), ...
    'Default solve is not exactly identical to order = 2 for the heterogeneous case.');
assert(isequal(second1, ref.case1.field), ...
    'Explicit order = 2 no longer matches the homogeneous legacy reference.');
assert(isequal(second2, ref.case2.field), ...
    'Explicit order = 2 no longer matches the heterogeneous legacy reference.');
assert(all(isfinite(first1), 'all') && all(isfinite(second1), 'all'), ...
    'Non-finite travel times returned in the homogeneous test.');

errorFirst = first1 - ref.case1.analytic;
errorSecond = second1 - ref.case1.analytic;
stats.firstRms = sqrt(mean(errorFirst.^2, 'all'));
stats.secondRms = sqrt(mean(errorSecond.^2, 'all'));
stats.firstMaxAbs = max(abs(errorFirst), [], 'all');
stats.secondMaxAbs = max(abs(errorSecond), [], 'all');

assert(stats.secondRms < stats.firstRms, ...
    'Second order did not reduce RMS error in the homogeneous test.');

fprintf('Order-switch test passed.\n');
fprintf('  First order:  RMS = %.6g s, max |error| = %.6g s\n', ...
    stats.firstRms, stats.firstMaxAbs);
fprintf('  Second order: RMS = %.6g s, max |error| = %.6g s\n', ...
    stats.secondRms, stats.secondMaxAbs);
end

function field = solveCase(testCase, order)
args = {testCase.slowness, 1/testCase.c0, testCase.dx, ...
    testCase.cx, testCase.cy, testCase.sx, testCase.sy};
if isempty(order)
    field = eikonalField(args{:});
else
    field = eikonalField(args{:}, order);
end
end
