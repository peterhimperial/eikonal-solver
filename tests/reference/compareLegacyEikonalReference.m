function stats = compareLegacyEikonalReference(referenceFile)
%COMPARELEGACYEIKONALREFERENCE Compare current output with the captured legacy solver.

if nargin < 1
    referenceFile = fullfile(fileparts(mfilename('fullpath')), ...
        'legacy_eikonal_reference.mat');
end

ref = load(referenceFile, 'case1', 'case2');

current1 = solveCase(ref.case1);
current2 = solveCase(ref.case2);

stats.case1 = compareFields(current1, ref.case1.field);
stats.case2 = compareFields(current2, ref.case2.field);

fprintf('Legacy comparison\n');
fprintf('  Homogeneous:  max |dt| = %.6g s, RMS = %.6g s\n', ...
    stats.case1.maxAbs, stats.case1.rms);
fprintf('  Heterogeneous: max |dt| = %.6g s, RMS = %.6g s\n', ...
    stats.case2.maxAbs, stats.case2.rms);
end

function field = solveCase(testCase)
centre = [testCase.cx testCase.cy];
sources = [testCase.sx(:) testCase.sy(:)];
field = eikonal.eikonalField(testCase.slowness, testCase.dx, centre, sources);
end

function out = compareFields(current, reference)
difference = current - reference;
out.maxAbs = max(abs(difference), [], 'all');
out.rms = sqrt(mean(difference.^2, 'all'));
out.nDifferent = nnz(difference ~= 0);
end
