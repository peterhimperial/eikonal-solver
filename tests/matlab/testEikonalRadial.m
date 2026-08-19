function stats = testEikonalRadial()
%TESTEIKONALRADIAL Check the solver against an analytic heterogeneous case.
%
% Slowness is radially symmetric about an on-grid source. It is constant
% close to the source, then increases quadratically with radius. Rays are
% therefore radial and the exact travel time is the radial slowness integral.

c0 = 1500;
s0 = 1/c0;
r0 = 50e-3;
dx = 10e-3;
nx = 41;
ny = 41;
centre = [0 0];
source = [0 0];

gx = ((1:nx) - (nx+1)/2) * dx;
gy = ((1:ny) - (ny+1)/2) * dx;
[GX, GY] = ndgrid(gx, gy);
r = hypot(GX, GY);
q = max(r-r0, 0);

slowness = s0 * (1 + 20*q.^2);
analytic = s0 * (r + (20/3)*q.^3);

first = eikonal.eikonalField(slowness, dx, centre, source, 1);
second = eikonal.eikonalField(slowness, dx, centre, source, 2);

errorFirst = first - analytic;
errorSecond = second - analytic;
stats.firstRms = sqrt(mean(errorFirst.^2, 'all'));
stats.secondRms = sqrt(mean(errorSecond.^2, 'all'));
stats.firstMaxAbs = max(abs(errorFirst), [], 'all');
stats.secondMaxAbs = max(abs(errorSecond), [], 'all');

assert(all(isfinite(first), 'all') && all(isfinite(second), 'all'), ...
    'Non-finite travel times returned in the radial test.');
assert(stats.secondRms < stats.firstRms, ...
    'Second order did not reduce RMS error in the radial test.');

fprintf('Radial heterogeneous test passed.\n');
fprintf('  First order:  RMS = %.6g s, max |error| = %.6g s\n', ...
    stats.firstRms, stats.firstMaxAbs);
fprintf('  Second order: RMS = %.6g s, max |error| = %.6g s\n', ...
    stats.secondRms, stats.secondMaxAbs);
end
