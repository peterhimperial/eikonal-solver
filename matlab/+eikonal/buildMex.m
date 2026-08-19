function buildMex()
%BUILDMEX Build the MATLAB MEX interfaces for the eikonal solver.
%
% Add the repository's matlab/ directory to the MATLAB path, then run
% eikonal.buildMex. Generated MEX files are placed alongside this file.

packageDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(packageDir);
rootDir = fileparts(matlabDir);
srcDir = fullfile(rootDir, 'src');

% Release any previously loaded copy before replacing the MEX binaries.
clear eikonal.eikonalField eikonal.rayProject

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

commonOptions = [{'-R2017b', '-outdir', packageDir, ['-I' srcDir]}, ...
    compileFlags, linkFlags];

mex(commonOptions{:}, '-output', 'eikonalField', ...
    fullfile(srcDir, 'grid2D.cpp'), ...
    fullfile(srcDir, 'eikonalField.cpp'), ...
    fullfile(packageDir, 'eikonalFieldMex.cpp'));

mex(commonOptions{:}, '-output', 'rayProject', ...
    fullfile(srcDir, 'grid2D.cpp'), ...
    fullfile(srcDir, 'rayProject.cpp'), ...
    fullfile(packageDir, 'rayProjectMex.cpp'));

rehash;
fprintf('Built:\n  %s\n  %s\n', ...
    fullfile(packageDir, ['eikonalField.' mexext]), ...
    fullfile(packageDir, ['rayProject.' mexext]));
end
