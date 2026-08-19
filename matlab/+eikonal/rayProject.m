function projection = rayProject( ...
    travelTimes, dx, centre, sources, receivers, residuals, ds)
%RAYPROJECT Project scalar residuals along eikonal rays.
%
% projection = eikonal.rayProject(travelTimes, dx, centre, sources, ...
%                         receivers, residuals, ds)
%
% travelTimes
%     Travel-time fields, size (nx, ny, nSources). The first dimension
%     is x, the second is y, and source is the final dimension.
%
% dx
%     Uniform grid spacing.
%
% centre
%     Grid centre [cx, cy].
%
% sources
%     Source coordinates, size (nSources, 2), with each row [x, y].
%
% receivers
%     Receiver coordinates, size (nReceivers, 2), with each row [x, y].
%
% residuals
%     Values to project, size (nReceivers, nSources).
%
% ds
%     Ray integration step.
%
% projection
%     Projected field, size (nx, ny), with x as the first dimension.
