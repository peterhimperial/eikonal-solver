function testEikonalValidation()
%TESTEIKONALVALIDATION Check input validation and source extent handling.

nx = 5;
ny = 7;
dx = 0.1;
cx = 0.2;
cy = -0.1;
s0 = 1/1500;
slowness = ones(nx, ny) * s0;

halfWidth = (nx-1)*dx/2;
halfHeight = (ny-1)*dx/2;
minX = cx-halfWidth;
maxX = cx+halfWidth;
minY = cy-halfHeight;
maxY = cy+halfHeight;

% Exact boundaries are valid.
boundaryX = [minX maxX cx cx];
boundaryY = [cy cy minY maxY];
field = eikonalField(slowness, s0, dx, cx, cy, boundaryX, boundaryY);
assert(all(isfinite(field), 'all'), ...
    'Sources exactly on the grid boundary should be accepted.');

assertError(@() eikonalField(slowness, s0, dx, cx, cy, maxX+dx*1e-6, cy), ...
    'eikonalField:invalidInput');
assertError(@() eikonalField(slowness, s0, dx, cx, cy, cx, minY-dx*1e-6), ...
    'eikonalField:invalidInput');
assertError(@() eikonalField(slowness, s0, 0, cx, cy, cx, cy), ...
    'eikonalField:invalidInput');
assertError(@() eikonalField(slowness, s0, dx, Inf, cy, cx, cy), ...
    'eikonalField:invalidInput');
assertError(@() eikonalField(slowness, s0, dx, cx, cy, NaN, cy), ...
    'eikonalField:invalidInput');
assertError(@() eikonalField(slowness, s0, dx, cx, cy, [cx cx], cy), ...
    'eikonalField:sourceDimensions');

bad = slowness;
bad(2, 3) = 0;
assertError(@() eikonalField(bad, s0, dx, cx, cy, cx, cy), ...
    'eikonalField:invalidInput');
bad(2, 3) = NaN;
assertError(@() eikonalField(bad, s0, dx, cx, cy, cx, cy), ...
    'eikonalField:invalidInput');

assertError(@() eikonalField(single(slowness), s0, dx, cx, cy, cx, cy), ...
    'eikonalField:slownessType');
assertError(@() eikonalField(complex(slowness), s0, dx, cx, cy, cx, cy), ...
    'eikonalField:slownessType');
assertError(@() eikonalField(reshape([slowness slowness], nx, ny, 2), ...
    s0, dx, cx, cy, cx, cy), 'eikonalField:slownessDimensions');
assertError(@() eikonalField(slowness, s0, dx, cx, cy, cx, cy, 3), ...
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
