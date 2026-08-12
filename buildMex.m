function buildMex()
%BUILDMEX Build the MATLAB MEX interfaces for the eikonal solver.
%
% The generated eikonalField and rayProject MEX files are placed in the
% repository root, not in src/. The build currently supports Linux with
% GCC-compatible compilers and Windows with Microsoft Visual C++.

rootDir = fileparts(mfilename('fullpath'));
srcDir = fullfile(rootDir, 'src');

% Release any previously loaded copy before replacing the MEX binaries.
clear eikonalField rayProject

if ispc
    compileFlags = {'COMPFLAGS=$COMPFLAGS /std:c++17 /openmp'};
    linkFlags = {};
elseif isunix && ~ismac
    compileFlags = {'CXXFLAGS=$CXXFLAGS -std=c++17 -fopenmp'};
    linkFlags = {'LDFLAGS=$LDFLAGS -fopenmp'};
else
    error('eikonal_solver:unsupportedPlatform', ...
        ['buildMex currently supports Linux and Windows. ', ...
         'The macOS OpenMP toolchain needs separate configuration.']);
end

commonOptions = [{'-R2017b', '-outdir', rootDir}, compileFlags, linkFlags];

mex(commonOptions{:}, '-output', 'eikonalField', ...
    fullfile(srcDir, 'grid2D.cpp'), ...
    fullfile(srcDir, 'eikonalField.cpp'), ...
    fullfile(srcDir, 'eikonalFieldMex.cpp'));

mex(commonOptions{:}, '-output', 'rayProject', ...
    fullfile(srcDir, 'grid2D.cpp'), ...
    fullfile(srcDir, 'rayProject.cpp'), ...
    fullfile(srcDir, 'rayProjectMex.cpp'));

rehash;
fprintf('Built:\n  %s\n  %s\n', ...
    fullfile(rootDir, ['eikonalField.' mexext]), ...
    fullfile(rootDir, ['rayProject.' mexext]));
end
