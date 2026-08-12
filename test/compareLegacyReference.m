function stats = compareLegacyReference(referenceFile)
%COMPARELEGACYREFERENCE Compare the current MEX with the captured legacy output.

if nargin < 1
    referenceFile = 'legacy_eikonal_reference.mat';
end

ref = load(referenceFile, 'case1', 'case2');

current1 = eikonalField(ref.case1.slowness, 1/ref.case1.c0, ref.case1.dx, ...
    ref.case1.cx, ref.case1.cy, ref.case1.sx, ref.case1.sy);
current2 = eikonalField(ref.case2.slowness, 1/ref.case2.c0, ref.case2.dx, ...
    ref.case2.cx, ref.case2.cy, ref.case2.sx, ref.case2.sy);

stats.case1 = compareFields(current1, ref.case1.field);
stats.case2 = compareFields(current2, ref.case2.field);

fprintf('Legacy comparison\n');
fprintf('  Homogeneous:  max |dt| = %.6g s, RMS = %.6g s\n', ...
    stats.case1.maxAbs, stats.case1.rms);
fprintf('  Heterogeneous: max |dt| = %.6g s, RMS = %.6g s\n', ...
    stats.case2.maxAbs, stats.case2.rms);
end

function out = compareFields(current, reference)
difference = current - reference;
out.maxAbs = max(abs(difference), [], 'all');
out.rms = sqrt(mean(difference.^2, 'all'));
out.nDifferent = nnz(difference ~= 0);
end
