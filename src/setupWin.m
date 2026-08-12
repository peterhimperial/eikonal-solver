pth= fileparts(mfilename('fullpath'));
cd(pth)
clear pth

mex COMPFLAGS="$COMPFLAGS /openmp" eikonalField.cpp mexGw.cpp
mex COMPFLAGS="$COMPFLAGS /openmp" rayProject.cpp rayProjectMex.cpp
