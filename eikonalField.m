function [ dist ] = eikonalField(slowness, s0, dx, cx, cy, sx, sy)
%eikonalField - solve eikonal equation for a given slowness field for a 
%number of source locations
%   
%   dist = eikonalField(slowness, s0, dx, cx, cy, sx, sy)
%
%slowness - slowness field (i.e. reciprocal of sound speed), x fast, y slow
%s0 - homogeneous background sound speed
%dx - mesh spacing
%cx, cy - centre of the mesh
%sx, sy - vectors (row or column) of the locations of the transducers
%dist - nx by ny by nSrc array containing the arrival time field
%
% Written by P. Huthwaite, April 2011
% Updated December 2011 (PH)
end

