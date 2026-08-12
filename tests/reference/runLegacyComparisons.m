function results = runLegacyComparisons()
%RUNLEGACYCOMPARISONS Compare current output with frozen historical results.
%
% These are provenance/regression comparisons, not correctness tests. The
% eikonal solver is expected to differ from the historical reference because
% its fast-marching causality and source initialisation have been corrected.

thisDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(fileparts(thisDir));
matlabDir = fullfile(rootDir, 'matlab');
matlabTestDir = fullfile(rootDir, 'tests', 'matlab');

oldPath = path;
cleanup = onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(matlabDir);
addpath(matlabTestDir);
addpath(thisDir);

requireExpectedMex('eikonalField', matlabDir);
requireExpectedMex('rayProject', matlabDir);

results.eikonal = compareLegacyEikonalReference( ...
    fullfile(thisDir, 'legacy_eikonal_reference.mat'));

rayReference = fullfile(thisDir, 'legacy_ray_project_reference.mat');
oldRayReference = fullfile(rootDir, 'test', 'legacy_ray_project_reference.mat');
if ~isfile(rayReference) && isfile(oldRayReference)
    warning('eikonal_solver:legacyReferenceLocation', ...
        ['Found legacy_ray_project_reference.mat in the old test/ directory. ', ...
         'Move it to tests/reference/.']);
    rayReference = oldRayReference;
end

if isfile(rayReference)
    results.rayProject = compareLegacyRayProjectReference(rayReference);
else
    warning('eikonal_solver:missingLegacyRayReference', ...
        'legacy_ray_project_reference.mat was not found; skipping that comparison.');
    results.rayProject = [];
end
end
