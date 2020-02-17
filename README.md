# eikonal_solver

ekionalField.m and rayProject.m files are just 'dummy' matlab scripts to provide help - the inputs match the mex files.

src/ contains the source code - you can compile with 'setupWin.m' and 'setupLin.m'.  You will need to be able to create mex files to be able to do this.
test/ contains some test code. This is not the neatest, but could be useful to get started.

Note that this is not 'production' level code - it is fairly easy to break. However, some general pointers:
You should make sure that all your points lie inside the domain given by the grid. 
There can be problems if you have very large contrasts.
Large contrasts close to the sources can be problematic too. 

I think there is higher order capability in here, but I may have switched it off by default, because it can cause problems. 
