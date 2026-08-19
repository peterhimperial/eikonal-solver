function stats = testEikonalSourceInitialisation()
%TESTEIKONALSOURCEINITIALISATION Check nodal interpolation around the source.
%
% For a linearly varying nodal slowness field, bilinear interpolation gives
% the exact slowness at an off-grid source and the trapezoidal source-to-node
% integral is exact along each straight seed segment.

nx = 7;
ny = 7;
dx = 0.1;
centre = [0.03 -0.02];

gx = ((1:nx) - (nx+1)/2) * dx + centre(1);
gy = ((1:ny) - (ny+1)/2) * dx + centre(2);
[GX, GY] = ndgrid(gx, gy);

base = 1/1500;
ax = 1.2e-4;
ay = -0.8e-4;
slowness = base + ax*GX + ay*GY;

% Source strictly inside one cell: exactly four surrounding nodes are seeded.
source = [gx(4) + 0.31*dx, gy(3) + 0.63*dx];
field = eikonal.eikonalField(slowness, dx, centre, source);
cornerX = [4 5];
cornerY = [3 4];
sourceSlowness = base + ax*source(1) + ay*source(2);

errors = zeros(2, 2);
for ix = 1:2
    for iy = 1:2
        i = cornerX(ix);
        j = cornerY(iy);
        distance = hypot(gx(i)-source(1), gy(j)-source(2));
        exact = distance * 0.5 * (sourceSlowness + slowness(i,j));
        errors(ix,iy) = field(i,j) - exact;
    end
end
stats.interiorMaxAbs = max(abs(errors), [], 'all');
assert(stats.interiorMaxAbs < 5e-18, ...
    'Off-grid source initialisation does not match the linear-slowness integral.');

% Source on a grid line: the local source stencil spans 3-by-2 nodes.
sourceLine = [gx(4), gy(3) + 0.37*dx];
fieldLine = eikonal.eikonalField(slowness, dx, centre, sourceLine);
sourceLineSlowness = base + ax*sourceLine(1) + ay*sourceLine(2);
lineX = [3 4 5];
lineErrors = zeros(3,2);
for ix = 1:3
    for iy = 1:2
        i = lineX(ix);
        j = cornerY(iy);
        distance = hypot(gx(i)-sourceLine(1), gy(j)-sourceLine(2));
        exact = distance * 0.5 * (sourceLineSlowness + slowness(i,j));
        lineErrors(ix,iy) = fieldLine(i,j) - exact;
    end
end
stats.lineMaxAbs = max(abs(lineErrors), [], 'all');
assert(stats.lineMaxAbs < 5e-18, ...
    'Grid-line source initialisation does not match the linear-slowness integral.');

% Source exactly on a node: use a 3-by-3 local source stencil.
sourceNode = [gx(4) gy(4)];
fieldNode = eikonal.eikonalField(slowness, dx, centre, sourceNode);
sourceNodeSlowness = slowness(4,4);
nodeY = [3 4 5];
nodeErrors = zeros(3,3);
for ix = 1:3
    for iy = 1:3
        i = lineX(ix);
        jj = nodeY(iy);
        distance = hypot(gx(i)-sourceNode(1), gy(jj)-sourceNode(2));
        exact = distance * 0.5 * (sourceNodeSlowness + slowness(i,jj));
        nodeErrors(ix,iy) = fieldNode(i,jj) - exact;
    end
end
stats.nodeMaxAbs = max(abs(nodeErrors), [], 'all');
stats.nodeTime = fieldNode(4,4);
assert(stats.nodeTime == 0 && stats.nodeMaxAbs < 5e-18, ...
    'On-node source stencil does not match the linear-slowness integral.');

fprintf('Source-initialisation test passed.\n');
fprintf('  Interior seed max |error| = %.6g s\n', stats.interiorMaxAbs);
fprintf('  Grid-line seed max |error| = %.6g s\n', stats.lineMaxAbs);
fprintf('  On-node seed max |error| = %.6g s\n', stats.nodeMaxAbs);
end
