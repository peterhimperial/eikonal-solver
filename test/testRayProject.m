function stats = testRayProject(referenceFilename)
%TESTRAYPROJECT Test parallel accumulation, boundaries and input validation.

if nargin < 1
    referenceFilename = fullfile(fileparts(mfilename('fullpath')), ...
        'legacy_ray_project_reference.mat');
end

stats.legacy = compareLegacyRayProjectReference(referenceFilename);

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

sx = [-16.3e-3, 12.2e-3, -8.7e-3, 18.1e-3];
sy = [4.7e-3, -15.4e-3, 18.2e-3, 10.3e-3];
rx = [22.4e-3, 27.1e-3, -3.2e-3, 12.6e-3, -30.2e-3];
ry = [11.2e-3, -18.5e-3, 29.4e-3, -26.8e-3, 5.5e-3];

nSrc = numel(sx);
nRec = numel(rx);
dist = zeros(nx, ny, nSrc);
for s = 1:nSrc
    dist(:,:,s) = hypot(X - sx(s), Y - sy(s)) / c;
end

residuals = zeros(nRec, nSrc);
for s = 1:nSrc
    for r = 1:nRec
        residuals(r,s) = 0.15*r*(-1)^(s-1) + 0.05*(s-1);
    end
end

centre = [cx cy];
sources = [sx(:) sy(:)];
receivers = [rx(:) ry(:)];

parallel = rayProject(dist, dx, centre, sources, receivers, residuals, ds);
parallelAgain = rayProject(dist, dx, centre, sources, receivers, residuals, ds);
assert(isequal(size(parallel), [nx ny]), ...
    'Projected field must have size [nx ny].');
assert(isequal(parallel, parallelAgain), ...
    'Repeated parallel ray projections should be deterministic.');

serial = zeros(nx, ny);
for s = 1:nSrc
    serial = serial + rayProject(dist(:,:,s), dx, centre, sources(s,:), ...
        receivers, residuals(:,s), ds);
end

stats.parallelMaxAbs = max(abs(parallel(:) - serial(:)));
scale = max(abs(serial(:)));
assert(stats.parallelMaxAbs <= 1e-12 * max(scale, 1), ...
    'Parallel accumulation differs unexpectedly from source-by-source accumulation.');

% Boundary receivers are now handled safely rather than indexing outside the grid.
maxX = cx + (nx-1)*dx/2;
boundary = rayProject(dist(:,:,1), dx, centre, sources(1,:), ...
    [maxX cy], 1, ds);
assert(all(isfinite(boundary(:))), 'Boundary receiver produced non-finite output.');

% Numerical/domain validation lives in the C++ core.
assertError(@() rayProject(dist(:,:,1), dx, centre, ...
    [maxX + dx*1e-6 sy(1)], receivers(1,:), 1, ds), ...
    'rayProject:invalidInput');
assertError(@() rayProject(dist(:,:,1), dx, centre, sources(1,:), ...
    [maxX + dx*1e-6 ry(1)], 1, ds), ...
    'rayProject:invalidInput');
assertError(@() rayProject(dist(:,:,1), dx, centre, sources(1,:), ...
    receivers(1,:), 1, 0), ...
    'rayProject:invalidInput');

badDist = dist(:,:,1);
badDist(10,10) = NaN;
assertError(@() rayProject(badDist, dx, centre, sources(1,:), ...
    receivers(1,:), 1, ds), ...
    'rayProject:invalidInput');

assertError(@() rayProject(dist(:,:,1), dx, centre, sources(1,:), ...
    receivers, ones(1, nRec), ds), ...
    'rayProject:residualDimensions');

assertError(@() rayProject(dist(:,:,1), dx, centre, sources, ...
    receivers, residuals, ds), 'rayProject:travelTimesDimensions');

fprintf('rayProject test passed.\n');
fprintf('Parallel/serial max |difference| = %.6g\n', stats.parallelMaxAbs);
end

function assertError(functionHandle, expectedId)
try
    tmp = functionHandle(); %#ok<NASGU>
    error('testRayProject:noError', ...
        'Expected error %s but no error was thrown.', expectedId);
catch errorInfo
    if strcmp(errorInfo.identifier, 'testRayProject:noError')
        rethrow(errorInfo)
    end
    assert(strcmp(errorInfo.identifier, expectedId), ...
        'Expected error ID %s but received %s.', ...
        expectedId, errorInfo.identifier);
end
end
