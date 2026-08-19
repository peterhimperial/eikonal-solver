function stats = testEikonalOrder()
%TESTEIKONALORDER Check the first/second-order switch analytically.
%
% A homogeneous medium gives an exact Euclidean-distance travel-time field.
% This test checks that:
%   1. omitting order is exactly equivalent to order = 2;
%   2. the multi-source output is x-first and source-last;
%   3. both first- and second-order solutions are finite; and
%   4. second order reduces the RMS error.

c = 1500;
dx = 10e-3;
nx = 41;
ny = 39;
centre = [12e-3 -7e-3];
sources = [ ...
    centre; ...
    37e-3 -21e-3; ...
    -81e-3 64e-3];

x = ((1:nx) - (nx+1)/2) * dx + centre(1);
y = ((1:ny) - (ny+1)/2) * dx + centre(2);
[X, Y] = ndgrid(x, y);
slowness = ones(nx, ny) / c;

analytic = zeros(nx, ny, size(sources, 1));
for n = 1:size(sources, 1)
    analytic(:,:,n) = hypot(X-sources(n,1), Y-sources(n,2)) / c;
end

default = eikonal.eikonalField(slowness, dx, centre, sources);
first = eikonal.eikonalField(slowness, dx, centre, sources, 1);
second = eikonal.eikonalField(slowness, dx, centre, sources, 2);

assert(isequal(size(second), [nx ny size(sources,1)]), ...
    'Travel-time output must have size [nx ny nSources].');
assert(isequal(default, second), ...
    'Default solve is not exactly identical to order = 2.');
assert(all(isfinite(first), 'all') && all(isfinite(second), 'all'), ...
    'Non-finite travel times returned in the homogeneous test.');

errorFirst = first - analytic;
errorSecond = second - analytic;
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
