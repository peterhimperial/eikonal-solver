function stats = compareLegacyRayProjectReference(filename)
%COMPARELEGACYRAYPROJECTREFERENCE Compare rayProject with frozen output.

if nargin < 1
    filename = fullfile(fileparts(mfilename('fullpath')), ...
        'legacy_ray_project_reference.mat');
end

reference = load(filename);
actual = rayProject(reference.dist, reference.dx, reference.cx, ...
    reference.cy, reference.ds, reference.sx, reference.sy, ...
    reference.rx, reference.ry, reference.projMat);

difference = actual - reference.projectedField;
stats.maxAbs = max(abs(difference(:)));
stats.rms = sqrt(mean(difference(:).^2));

fprintf('Legacy rayProject comparison\n');
fprintf('  max |difference| = %.6g\n', stats.maxAbs);
fprintf('  RMS difference   = %.6g\n', stats.rms);

assert(stats.maxAbs == 0, ...
    'rayProject output differs from the frozen single-source reference.');
end
