function projection = rayProject( ...
    travelTimes, dx, centre, sources, receivers, residuals, ds)
%RAYPROJECT Deposit scalar residuals along finite-width eikonal rays.
%
% projection = eikonal.rayProject(travelTimes, dx, centre, sources, ...
%                                 receivers, residuals, ds)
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
%     Ray-tracing step. Rays are followed from each receiver towards its
%     source along the negative normalised travel-time gradient.
%
% projection
%     Projected field, size (nx, ny), with x as the first dimension.
%     Each accepted ray segment deposits residual*dx with a transverse Hann
%     weight 0.5*(1+cos(pi*d/(2*dx))) for perpendicular distance d <= 2*dx.
%     Contributions from all source-receiver pairs are accumulated without
%     further normalisation.
