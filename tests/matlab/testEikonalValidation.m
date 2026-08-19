function testEikonalValidation()
%TESTEIKONALVALIDATION Check input validation and source extent handling.

nx = 5;
ny = 7;
dx = 0.1;
centre = [0.2 -0.1];
cx = centre(1);
cy = centre(2);
slowness = ones(nx, ny) / 1500;

halfWidth = (nx-1)*dx/2;
halfHeight = (ny-1)*dx/2;
minX = cx-halfWidth;
maxX = cx+halfWidth;
minY = cy-halfHeight;
maxY = cy+halfHeight;

% Exact boundaries are valid.
boundarySources = [minX cy; maxX cy; cx minY; cx maxY];
field = eikonal.eikonalField(slowness, dx, centre, boundarySources);
assert(all(isfinite(field), 'all'), ...
    'Sources exactly on the grid boundary should be accepted.');

assertError(@() eikonal.eikonalField(slowness, dx, centre, [maxX+dx*1e-6 cy]), ...
    'eikonalField:invalidInput');
assertError(@() eikonal.eikonalField(slowness, dx, centre, [cx minY-dx*1e-6]), ...
    'eikonalField:invalidInput');
assertError(@() eikonal.eikonalField(slowness, 0, centre, [cx cy]), ...
    'eikonalField:invalidInput');
assertError(@() eikonal.eikonalField(slowness, dx, [Inf cy], [cx cy]), ...
    'eikonalField:invalidInput');
assertError(@() eikonal.eikonalField(slowness, dx, centre, [NaN cy]), ...
    'eikonalField:invalidInput');

bad = slowness;
bad(2, 3) = 0;
assertError(@() eikonal.eikonalField(bad, dx, centre, [cx cy]), ...
    'eikonalField:invalidInput');
bad(2, 3) = NaN;
assertError(@() eikonal.eikonalField(bad, dx, centre, [cx cy]), ...
    'eikonalField:invalidInput');

assertError(@() eikonal.eikonalField(single(slowness), dx, centre, [cx cy]), ...
    'eikonalField:slownessType');
assertError(@() eikonal.eikonalField(complex(slowness), dx, centre, [cx cy]), ...
    'eikonalField:slownessType');
assertError(@() eikonal.eikonalField(reshape([slowness slowness], nx, ny, 2), ...
    dx, centre, [cx cy]), 'eikonalField:slownessDimensions');
assertError(@() eikonal.eikonalField(slowness, dx, centre(1), [cx cy]), ...
    'eikonalField:centre');
assertError(@() eikonal.eikonalField(slowness, dx, centre, [cx; cy]), ...
    'eikonalField:sourceDimensions');
assertError(@() eikonal.eikonalField(slowness, dx, centre, [cx cy], 3), ...
    'eikonalField:order');

fprintf('Input-validation test passed.\n');
end

function assertError(functionHandle, expectedId)
try
    tmp = functionHandle(); %#ok<NASGU>
catch errorInfo
    assert(strcmp(errorInfo.identifier, expectedId), ...
        'Expected error ID %s but received %s.', expectedId, errorInfo.identifier);
    return
end
error('Expected error ID %s, but no error was raised.', expectedId);
end
