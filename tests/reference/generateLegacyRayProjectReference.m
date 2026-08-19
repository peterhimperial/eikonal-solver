function generateLegacyRayProjectReference(filename)
%GENERATELEGACYRAYPROJECTREFERENCE Freeze pre-refactor rayProject behaviour.
%
% This deliberately uses one source so that the OpenMP data race in the
% historical multi-source MEX cannot affect the reference output.

if nargin < 1
    filename = fullfile(fileparts(mfilename('fullpath')), ...
        'legacy_ray_project_reference.mat');
end

nx = 101;
ny = 91;
dx = 1e-3;
cx = 2e-3;
cy = -3e-3;
ds = 0.4e-3;
c = 1500;

x = ((0:nx-1) - (nx-1)/2) * dx + cx;
y = ((0:ny-1) - (ny-1)/2) * dx + cy;
[X, Y] = ndgrid(x, y);

sx = -16.3e-3;
sy = 4.7e-3;
dist = hypot(X - sx, Y - sy) / c;

rx = [22.4e-3, 27.1e-3, -3.2e-3, 12.6e-3];
ry = [11.2e-3, -18.5e-3, 29.4e-3, -26.8e-3];
projMat = [1.0; -0.4; 0.7; 1.2];

projectedField = eikonal.rayProject(dist, dx, cx, cy, ds, ...
    sx, sy, rx, ry, projMat);

mexPath = which('eikonal.rayProject');
generated = datestr(now, 30); %#ok<DATST>

save(filename, 'dist', 'dx', 'cx', 'cy', 'ds', ...
    'sx', 'sy', 'rx', 'ry', 'projMat', 'projectedField', ...
    'mexPath', 'generated');

fprintf('Saved legacy rayProject reference to %s\n', filename);
fprintf('rayProject used: %s\n', mexPath);
end
