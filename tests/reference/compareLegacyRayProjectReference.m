function stats = compareLegacyRayProjectReference(filename)
%COMPARELEGACYRAYPROJECTREFERENCE Compare rayProject with frozen output.

if nargin < 1
    filename = fullfile(fileparts(mfilename('fullpath')), ...
        'legacy_ray_project_reference.mat');
end

reference = load(filename);
centre = [reference.cx reference.cy];
sources = [reference.sx(:) reference.sy(:)];
receivers = [reference.rx(:) reference.ry(:)];
actual = eikonal.rayProject(reference.dist, reference.dx, centre, sources, ...
    receivers, reference.projMat, reference.ds);

difference = actual - reference.projectedField;
stats.maxAbs = max(abs(difference(:)));
stats.rms = sqrt(mean(difference(:).^2));

fprintf('Legacy rayProject comparison\n');
fprintf('  max |difference| = %.6g\n', stats.maxAbs);
fprintf('  RMS difference   = %.6g\n', stats.rms);

assert(stats.maxAbs == 0, ...
    'rayProject output differs from the frozen single-source reference.');
end
