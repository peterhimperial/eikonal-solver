function requireExpectedMex(functionName, matlabDir)
%REQUIREEXPECTEDMEX Check that MATLAB resolves a function to this repository.

expected = fullfile(matlabDir, [functionName '.' mexext]);
actual = which(functionName);

if isempty(actual)
    error('eikonal_solver:missingMex', ...
        '%s is not on the MATLAB path. Run matlab/buildMex first.', functionName);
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
