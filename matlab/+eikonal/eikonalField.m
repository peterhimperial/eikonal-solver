function travelTimes = eikonalField(slowness, dx, centre, sources, order)
%EIKONALFIELD Solve the eikonal equation on a two-dimensional grid.
%
% travelTimes = eikonal.eikonalField(slowness, dx, centre, sources)
% travelTimes = eikonal.eikonalField(slowness, dx, centre, sources, order)
%
% slowness
%     Slowness field, size (nx, ny). The first dimension is x and the
%     second dimension is y.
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
% order
%     Optional accuracy order: 1 or 2. Default is 2.
%
% travelTimes
%     Travel-time fields, size (nx, ny, nSources). The first two
%     dimensions are x and y; source is the final dimension.
%
