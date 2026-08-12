#ifndef RAY_PROJECT_H
#define RAY_PROJECT_H

enum class RayProjectStatus {
    Success = 0,
    ZeroGradient,
    RayLeftGrid,
    IterationLimit
};

// Project all residuals back along rays defined by travel-time gradients.
// Arrays use MATLAB/Fortran ordering: each nx-by-ny travel-time field is
// contiguous, and residuals are indexed receiver + source*nReceivers.
// Throws std::invalid_argument for invalid physical/numerical inputs.
RayProjectStatus rayProject(
    int nx, int ny, double dx, double cx, double cy, double ds,
    const double* travelTimes, int nTravelFields,
    const double* sourceX, const double* sourceY, int nSources,
    const double* receiverX, const double* receiverY, int nReceivers,
    const double* residuals, double* projectedField);

#endif // RAY_PROJECT_H
