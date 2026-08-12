function results = runAllTests()
%RUNALLTESTS Run the current MATLAB correctness and validation tests.
%
% Historical comparisons against the pre-refactor solver are intentionally
% separate; use tests/reference/runLegacyComparisons for those.

thisDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(fileparts(thisDir));
matlabDir = fullfile(rootDir, 'matlab');

oldPath = path;
cleanup = onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(matlabDir);
addpath(thisDir);

requireExpectedMex('eikonalField', matlabDir);
requireExpectedMex('rayProject', matlabDir);

results.eikonalOrder = testEikonalOrder();
results.eikonalRadial = testEikonalRadial();
results.eikonalSource = testEikonalSourceInitialisation();
testEikonalValidation();
results.rayProject = testRayProject();

fprintf('All current eikonal_solver MATLAB tests passed.\n');
end
