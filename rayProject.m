function [grad] = rayProject(dist, dx, cx, cy, ds, sx, sy, rx, ry, projMat)
%rayProject - project scalar values along a series of rays e.g. to 
%calculate a cost function gradient
%   
% grad = rayProject(dist, dx, cx, cy, ds, sx, sy, rx, ry, projMat);
%
%dist - arrival time fields, as output from eikonalField, nx by ny by nSrc
%dx - mesh spacing
%cx, cy - centre of grid
%ds - stepping length along ray
%sx, sy - vectors of source transducers (nSrc long)
%rx, ry - vectors of receiver transducers (nRec long)
%projMat - matrix size nRec by nSrc containing the scalars to be projected
%            along each ray
%grad - resulting projected field
%
% Written by P. Huthwaite, April 2011
end

