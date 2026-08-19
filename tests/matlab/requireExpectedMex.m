function requireExpectedMex(functionName, matlabDir)
%REQUIREEXPECTEDMEX Check that MATLAB resolves a function to this repository.

qualifiedName = ['eikonal.' functionName];
expected = fullfile(matlabDir, '+eikonal', [functionName '.' mexext]);
actual = which(qualifiedName);

if isempty(actual)
    error('eikonal_solver:missingMex', ...
        ['%s is not on the MATLAB path. Add the repository matlab ', ...
         'directory and run eikonal.buildMex first.'], qualifiedName);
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
        qualifiedName, actual, expected);
end
end
