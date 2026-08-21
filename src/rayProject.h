#ifndef RAY_PROJECT_H
#define RAY_PROJECT_H

#include "grid2D.h"

namespace eikonal {

enum class ProjectionStatus {
    Success = 0,
    ZeroGradient,
    RayLeftGrid,
    IterationLimit
};

// Project all residuals back along rays defined by travel-time gradients.
// Rays are traced from receivers towards sources in steps ds along the
// negative normalised gradient. Each accepted ray segment deposits residual
// times dx with a transverse Hann weight 0.5*(1+cos(pi*d/(2*dx))) for
// perpendicular distance d <= 2*dx. Contributions accumulate without further
// normalisation.
// Spatial fields are x-first and source-last. A travel-time sample at
// (ix, iy, source) is stored at ix + nx * (iy + ny * source). Residuals are
// stored receiver-first/source-last: receiver + nReceivers * source.
// Throws std::invalid_argument for invalid physical/numerical inputs.
ProjectionStatus projectRays(
    const Grid2D& grid, double ds,
    const double* travelTimes, int nTravelFields,
    const double* sourceX, const double* sourceY, int nSources,
    const double* receiverX, const double* receiverY, int nReceivers,
    const double* residuals, double* projectedField);

} // namespace eikonal

#endif // RAY_PROJECT_H
