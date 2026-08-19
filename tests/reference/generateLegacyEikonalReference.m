function generateLegacyEikonalReference(outputFile)
%GENERATELEGACYEIKONALREFERENCE Capture deterministic outputs from the old solver.
%
% Run this with the existing eikonalField MEX on the MATLAB path BEFORE
% replacing/recompiling it. The resulting MAT file can then be used as a
% regression reference for the cleaned implementation.

if nargin < 1
    outputFile = fullfile(fileparts(mfilename('fullpath')), ...
        'legacy_eikonal_reference.mat');
end

solverPath = which('eikonal.eikonalField');
if isempty(solverPath)
    error('eikonalField is not on the MATLAB path.');
end
fprintf('Using eikonalField: %s\n', solverPath);

%% Case 1: homogeneous medium, including off-grid source positions
case1.c0 = 1500;
case1.dx = 10e-3;
case1.nx = 41;
case1.ny = 39;
case1.cx = 12e-3;
case1.cy = -7e-3;
case1.gx = ((1:case1.nx) - (case1.nx+1)/2) * case1.dx + case1.cx;
case1.gy = ((1:case1.ny) - (case1.ny+1)/2) * case1.dx + case1.cy;
[GX, GY] = ndgrid(case1.gx, case1.gy);
case1.slowness = ones(case1.nx, case1.ny) / case1.c0;
case1.sx = [case1.cx, 37e-3, -81e-3];
case1.sy = [case1.cy, -21e-3, 64e-3];

% The second argument is retained exactly as used by the legacy example.
% The current gateway reads it but does not use it.
case1.field = eikonal.eikonalField(case1.slowness, 1/case1.c0, case1.dx, ...
    case1.cx, case1.cy, case1.sx, case1.sy);

case1.analytic = zeros(size(case1.field));
for n = 1:numel(case1.sx)
    case1.analytic(:,:,n) = hypot(GX-case1.sx(n), GY-case1.sy(n)) / case1.c0;
end
case1.error = case1.field - case1.analytic;
case1.rmsError = squeeze(sqrt(mean(case1.error.^2, [1 2])));
case1.maxAbsError = squeeze(max(abs(case1.error), [], [1 2]));

fprintf('Homogeneous RMS errors (s):\n');
disp(case1.rmsError(:).')
fprintf('Homogeneous max abs errors (s):\n');
disp(case1.maxAbsError(:).')

%% Case 2: heterogeneous example based on the original heterogeneous-field example
case2.c0 = 1500;
case2.cCyl = 3500;
case2.rCyl = 60e-3;
case2.smoothingFraction = 0.2;
case2.dx = 10e-3;
case2.nx = 40;
case2.ny = 40;
case2.cx = 0;
case2.cy = 0;
case2.gx = ((1:case2.nx) - (case2.nx+1)/2) * case2.dx;
case2.gy = ((1:case2.ny) - (case2.ny+1)/2) * case2.dx;
[GX, GY] = ndgrid(case2.gx, case2.gy);
GR = hypot(GX + case2.rCyl/2, GY);
sm = case2.smoothingFraction;
case2.cMap = case2.c0 + (case2.cCyl-case2.c0) * 0.5 .* ...
    (1 + cos(pi * (GR-case2.rCyl*(1-sm/2)) / (sm*case2.rCyl)));
case2.cMap(GR < case2.rCyl*(1-sm/2)) = case2.cCyl;
case2.cMap(GR > case2.rCyl*(1+sm/2)) = case2.c0;
case2.slowness = 1 ./ case2.cMap;

% Eight sources are enough for regression while keeping the reference small.
case2.nArray = 8;
case2.rArray = 0.08;
alpha = (0:case2.nArray-1) / case2.nArray * 2*pi;
case2.sx = case2.rArray*cos(alpha);
case2.sy = case2.rArray*sin(alpha);
case2.field = eikonal.eikonalField(case2.slowness, 1/case2.c0, case2.dx, ...
    case2.cx, case2.cy, case2.sx, case2.sy);

metadata.created = datetime('now');
metadata.matlabVersion = version;
metadata.mexExtension = mexext;
metadata.solverPath = solverPath;

save(outputFile, 'case1', 'case2', 'metadata', '-v7');
fprintf('Saved legacy reference to %s\n', outputFile);
end
