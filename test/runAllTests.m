function results = runAllTests()
%RUNALLTESTS Run the MATLAB regression and validation tests.

thisDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(thisDir);

oldPath = path;
cleanup = onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(rootDir);
addpath(thisDir);

requireExpectedMex('eikonalField', rootDir);
requireExpectedMex('rayProject', rootDir);

eikonalReference = fullfile(thisDir, 'legacy_eikonal_reference.mat');
rayReference = fullfile(thisDir, 'legacy_ray_project_reference.mat');

results.eikonalOrder = testEikonalOrder(eikonalReference);
results.eikonalRadial = testEikonalRadial();
results.eikonalSource = testEikonalSourceInitialisation();
results.eikonalLegacy = compareLegacyReference(eikonalReference);

testEikonalValidation();

results.rayProject = testRayProject(rayReference);
results.rayLegacy = results.rayProject.legacy;

fprintf('All eikonal_solver tests passed.\n');
end

function requireExpectedMex(functionName, rootDir)
expected = fullfile(rootDir, [functionName '.' mexext]);
actual = which(functionName);

if isempty(actual)
    error('eikonal_solver:missingMex', ...
        '%s is not on the MATLAB path. Run buildMex first.', functionName);
end

if ispc
    matches = strcmpi(actual, expected);
else
    matches = strcmp(actual, expected);
end

if ~matches
    error('eikonal_solver:wrongMex', ...
        ['MATLAB is resolving %s to:\n  %s\nExpected:\n  %s\n', ...
         'Remove the shadowing file/path before running the tests.'], ...
        functionName, actual, expected);
end
end
