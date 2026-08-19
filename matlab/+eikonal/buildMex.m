function buildMex()
%BUILDMEX Build the MATLAB MEX interfaces for the eikonal solver.
%
% Add the repository's matlab/ directory to the MATLAB path, then run
% buildMex. Generated MEX files are placed alongside this file.

matlabDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(matlabDir);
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

commonOptions = [{'-R2017b', '-outdir', matlabDir, ['-I' srcDir]}, ...
    compileFlags, linkFlags];

mex(commonOptions{:}, '-output', 'eikonalField', ...
    fullfile(srcDir, 'grid2D.cpp'), ...
    fullfile(srcDir, 'eikonalField.cpp'), ...
    fullfile(matlabDir, 'eikonalFieldMex.cpp'));

mex(commonOptions{:}, '-output', 'rayProject', ...
    fullfile(srcDir, 'grid2D.cpp'), ...
    fullfile(srcDir, 'rayProject.cpp'), ...
    fullfile(matlabDir, 'rayProjectMex.cpp'));

rehash;
fprintf('Built:\n  %s\n  %s\n', ...
    fullfile(matlabDir, ['eikonalField.' mexext]), ...
    fullfile(matlabDir, ['rayProject.' mexext]));
end
