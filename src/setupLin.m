pth= fileparts(mfilename('fullpath'));
cd(pth)
clear pth

mex CXXFLAGS="\$CXXFLAGS -fopenmp" LDFLAGS="\$LDFLAGS -fopenmp" eikonalField.cpp mexGw.cpp
mex CXXFLAGS="\$CXXFLAGS -fopenmp" LDFLAGS="\$LDFLAGS -fopenmp" rayProject.cpp rayProjectMex.cpp


%clear functions
%copyfile('eikonalField.mexa64', '../');
%copyfile('rayProject.mexa64', '../');