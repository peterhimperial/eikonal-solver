#include "rayProject.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <omp.h>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr int kMaximumRaySteps = 10000;

bool pointInsideGrid(int nx, int ny, double dx, double cx, double cy,
                     double x, double y) {
    const double halfWidth = static_cast<double>(nx - 1) * dx / 2.;
    const double halfHeight = static_cast<double>(ny - 1) * dx / 2.;
    const double minX = cx - halfWidth;
    const double maxX = cx + halfWidth;
    const double minY = cy - halfHeight;
    const double maxY = cy + halfHeight;

    return x >= minX && x <= maxX && y >= minY && y <= maxY;
}

void validatePoint(int nx, int ny, double dx, double cx, double cy,
                   double x, double y, const char* description) {
    if (!std::isfinite(x) || !std::isfinite(y)) {
        throw std::invalid_argument(std::string(description) +
                                    " coordinates must be finite.");
    }
    if (!pointInsideGrid(nx, ny, dx, cx, cy, x, y)) {
        throw std::invalid_argument(std::string(description) +
                                    " lies outside the travel-time grid.");
    }
}

void validateInputs(
    int nx, int ny, double dx, double cx, double cy, double ds,
    const double* travelTimes, int nTravelFields,
    const double* sourceX, const double* sourceY, int nSources,
    const double* receiverX, const double* receiverY, int nReceivers,
    const double* residuals, double* projectedField) {

    if (nx < 2 || ny < 2) {
        throw std::invalid_argument("Travel-time grid must be at least 2 by 2.");
    }
    if (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) >
        static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::invalid_argument("Travel-time grid contains too many nodes.");
    }
    if (!std::isfinite(dx) || dx <= 0.) {
        throw std::invalid_argument("Grid spacing dx must be finite and positive.");
    }
    if (!std::isfinite(ds) || ds <= 0.) {
        throw std::invalid_argument("Ray step ds must be finite and positive.");
    }
    if (!std::isfinite(cx) || !std::isfinite(cy)) {
        throw std::invalid_argument("Grid centre coordinates must be finite.");
    }
    if (nSources < 1 || nReceivers < 1) {
        throw std::invalid_argument("At least one source and one receiver are required.");
    }
    if (nTravelFields < nSources) {
        throw std::invalid_argument(
            "Number of travel-time fields must be at least the number of sources.");
    }
    if (travelTimes == nullptr || sourceX == nullptr || sourceY == nullptr ||
        receiverX == nullptr || receiverY == nullptr || residuals == nullptr ||
        projectedField == nullptr) {
        throw std::invalid_argument("Input and output pointers must not be null.");
    }

    const int nNodes = nx * ny;
    for (int source = 0; source < nSources; ++source) {
        validatePoint(nx, ny, dx, cx, cy, sourceX[source], sourceY[source],
                      "Source");
        const double* field = travelTimes + source * nNodes;
        for (int node = 0; node < nNodes; ++node) {
            if (!std::isfinite(field[node])) {
                throw std::invalid_argument(
                    "Travel-time values must all be finite.");
            }
        }
    }

    for (int receiver = 0; receiver < nReceivers; ++receiver) {
        validatePoint(nx, ny, dx, cx, cy,
                      receiverX[receiver], receiverY[receiver], "Receiver");
    }

    for (int source = 0; source < nSources; ++source) {
        for (int receiver = 0; receiver < nReceivers; ++receiver) {
            if (!std::isfinite(residuals[receiver + source * nReceivers])) {
                throw std::invalid_argument("Projected residuals must all be finite.");
            }
        }
    }
}

// Preserve the historical interpolation exactly away from boundaries.
void getInteriorGradient(double& gx, double& gy, double px, double py,
                         const double* travelTimes,
                         int nx, double dx, double cx, double cy,
                         double mx, double my) {
    double ex;
    double ey;
    double weight;
    double ua;
    double ub;
    int lx = 0;
    int ly = 0;

    gx = 0.;
    for (int interpolationPoint = 0; interpolationPoint < 4;
         ++interpolationPoint) {
        ex = (px - cx) / dx + mx - 0.5;
        ey = (py - cy) / dx + my;
        switch (interpolationPoint) {
        case 0:
            lx = static_cast<int>(std::floor(ex));
            ly = static_cast<int>(std::floor(ey));
            break;
        case 1:
            lx = static_cast<int>(std::floor(ex)) + 1;
            ly = static_cast<int>(std::floor(ey));
            break;
        case 2:
            lx = static_cast<int>(std::floor(ex)) + 1;
            ly = static_cast<int>(std::floor(ey)) + 1;
            break;
        case 3:
            lx = static_cast<int>(std::floor(ex));
            ly = static_cast<int>(std::floor(ey)) + 1;
            break;
        }
        weight = (1. - std::abs(ex - lx)) * (1. - std::abs(ey - ly));
        ua = travelTimes[lx + ly * nx];
        ub = travelTimes[(lx + 1) + ly * nx];
        gx += weight * (ub - ua) / dx;
    }

    gy = 0.;
    for (int interpolationPoint = 0; interpolationPoint < 4;
         ++interpolationPoint) {
        ex = (px - cx) / dx + mx;
        ey = (py - cy) / dx + my - 0.5;
        switch (interpolationPoint) {
        case 0:
            lx = static_cast<int>(std::floor(ex));
            ly = static_cast<int>(std::floor(ey));
            break;
        case 1:
            lx = static_cast<int>(std::floor(ex)) + 1;
            ly = static_cast<int>(std::floor(ey));
            break;
        case 2:
            lx = static_cast<int>(std::floor(ex)) + 1;
            ly = static_cast<int>(std::floor(ey)) + 1;
            break;
        case 3:
            lx = static_cast<int>(std::floor(ex));
            ly = static_cast<int>(std::floor(ey)) + 1;
            break;
        }
        weight = (1. - std::abs(ex - lx)) * (1. - std::abs(ey - ly));
        ua = travelTimes[lx + ly * nx];
        ub = travelTimes[lx + (ly + 1) * nx];
        gy += weight * (ub - ua) / dx;
    }
}

// Near an outer boundary the historical four-point gradient stencil indexes
// outside the array. Use the derivative of bilinear interpolation there.
void getBoundaryGradient(double& gx, double& gy, double px, double py,
                         const double* travelTimes,
                         int nx, int ny, double dx, double cx, double cy,
                         double mx, double my) {
    double xIndex = (px - cx) / dx + mx;
    double yIndex = (py - cy) / dx + my;
    xIndex = std::max(0., std::min(xIndex, static_cast<double>(nx - 1)));
    yIndex = std::max(0., std::min(yIndex, static_cast<double>(ny - 1)));

    int x0 = static_cast<int>(std::floor(xIndex));
    int y0 = static_cast<int>(std::floor(yIndex));
    if (x0 == nx - 1) {
        --x0;
    }
    if (y0 == ny - 1) {
        --y0;
    }
    const int x1 = x0 + 1;
    const int y1 = y0 + 1;
    const double tx = xIndex - x0;
    const double ty = yIndex - y0;

    const double t00 = travelTimes[x0 + y0 * nx];
    const double t10 = travelTimes[x1 + y0 * nx];
    const double t01 = travelTimes[x0 + y1 * nx];
    const double t11 = travelTimes[x1 + y1 * nx];

    gx = ((1. - ty) * (t10 - t00) + ty * (t11 - t01)) / dx;
    gy = ((1. - tx) * (t01 - t00) + tx * (t11 - t10)) / dx;
}

bool getGradient(double& gx, double& gy, double px, double py,
                 const double* travelTimes,
                 int nx, int ny, double dx, double cx, double cy,
                 double mx, double my) {
    const double xIndex = (px - cx) / dx + mx;
    const double yIndex = (py - cy) / dx + my;

    if (xIndex >= 0.5 && xIndex < static_cast<double>(nx) - 1.5 &&
        yIndex >= 0.5 && yIndex < static_cast<double>(ny) - 1.5) {
        getInteriorGradient(gx, gy, px, py, travelTimes,
                            nx, dx, cx, cy, mx, my);
    } else {
        getBoundaryGradient(gx, gy, px, py, travelTimes,
                            nx, ny, dx, cx, cy, mx, my);
    }

    const double norm = std::sqrt(gx * gx + gy * gy);
    if (!(norm > 0.) || !std::isfinite(norm)) {
        return false;
    }
    gx /= norm;
    gy /= norm;
    return true;
}

RayProjectStatus projectSingleRay(
    int nx, int ny, double dx, double cx, double cy, double ds,
    double sourceX, double sourceY, double receiverX, double receiverY,
    const double* travelTimes, double residual, double* projectedField) {

    if (sourceX == receiverX && sourceY == receiverY) {
        return RayProjectStatus::Success;
    }
    if (residual == 0.) {
        return RayProjectStatus::Success;
    }

    const double mx = static_cast<double>(nx - 1) / 2.;
    const double my = static_cast<double>(ny - 1) / 2.;
    double px = receiverX;
    double py = receiverY;
    double previousGx = 0.;
    double previousGy = 0.;

    for (int rayStep = 0; rayStep <= kMaximumRaySteps; ++rayStep) {
        if (!pointInsideGrid(nx, ny, dx, cx, cy, px, py)) {
            return RayProjectStatus::RayLeftGrid;
        }

        double gx = 0.;
        double gy = 0.;
        if (!getGradient(gx, gy, px, py, travelTimes,
                         nx, ny, dx, cx, cy, mx, my)) {
            return RayProjectStatus::ZeroGradient;
        }
        if (previousGx == 0. && previousGy == 0.) {
            previousGx = gx;
            previousGy = gy;
        }

        const int tileX = static_cast<int>(
            std::ceil(((px - cx) / dx + mx) - 0.5));
        const int tileY = static_cast<int>(
            std::ceil(((py - cy) / dx + my) - 0.5));

        const int minTx = std::max(0, tileX - 1);
        const int maxTx = std::min(nx - 1, tileX + 1);
        const int minTy = std::max(0, tileY - 1);
        const int maxTy = std::min(ny - 1, tileY + 1);

        for (int x = minTx; x <= maxTx; ++x) {
            const double locationX = (x - mx) * dx + cx;
            for (int y = minTy; y <= maxTy; ++y) {
                const double locationY = (y - my) * dx + cy;
                const double start =
                    (locationX - px) * (-previousGx) +
                    (locationY - py) * (-previousGy);
                const double end =
                    (locationX - px) * gx +
                    (locationY - py) * gy + ds;

                if (start > 0. && end > 0.) {
                    const double perpendicularDistance = std::abs(
                        (locationX - px) * (-gy) +
                        (locationY - py) * gx);
                    if (perpendicularDistance <= 2. * dx) {
                        const double lineIntegral =
                            0.5 * (1. + std::cos(
                                perpendicularDistance / (2. * dx) * kPi)) * dx;
                        projectedField[x + y * nx] += lineIntegral * residual;
                    }
                }
            }
        }

        px -= ds * gx;
        py -= ds * gy;
        previousGx = gx;
        previousGy = gy;

        if (std::abs(px - sourceX) < 2. * dx &&
            std::abs(py - sourceY) < 2. * dx) {
            return RayProjectStatus::Success;
        }

        if (rayStep == kMaximumRaySteps) {
            return RayProjectStatus::IterationLimit;
        }
    }

    return RayProjectStatus::IterationLimit;
}

} // namespace

RayProjectStatus rayProject(
    int nx, int ny, double dx, double cx, double cy, double ds,
    const double* travelTimes, int nTravelFields,
    const double* sourceX, const double* sourceY, int nSources,
    const double* receiverX, const double* receiverY, int nReceivers,
    const double* residuals, double* projectedField) {

    validateInputs(nx, ny, dx, cx, cy, ds,
                   travelTimes, nTravelFields,
                   sourceX, sourceY, nSources,
                   receiverX, receiverY, nReceivers,
                   residuals, projectedField);

    const int nNodes = nx * ny;
    std::fill(projectedField, projectedField + nNodes, 0.);

    const int nThreads = std::max(1, std::min(nSources, omp_get_max_threads()));
    std::vector<std::vector<double>> threadFields(
        nThreads, std::vector<double>(nNodes, 0.));
    std::vector<RayProjectStatus> sourceStatus(
        nSources, RayProjectStatus::Success);

    #pragma omp parallel num_threads(nThreads)
    {
        const int thread = omp_get_thread_num();
        double* localField = threadFields[thread].data();

        #pragma omp for schedule(static)
        for (int source = 0; source < nSources; ++source) {
            const double* field = travelTimes + source * nNodes;
            for (int receiver = 0; receiver < nReceivers; ++receiver) {
                const RayProjectStatus status = projectSingleRay(
                    nx, ny, dx, cx, cy, ds,
                    sourceX[source], sourceY[source],
                    receiverX[receiver], receiverY[receiver],
                    field, residuals[receiver + source * nReceivers],
                    localField);
                if (status != RayProjectStatus::Success) {
                    sourceStatus[source] = status;
                    break;
                }
            }
        }
    }

    for (int source = 0; source < nSources; ++source) {
        if (sourceStatus[source] != RayProjectStatus::Success) {
            return sourceStatus[source];
        }
    }

    // Fixed-order reduction removes the data race in the historical MEX.
    for (int thread = 0; thread < nThreads; ++thread) {
        const double* localField = threadFields[thread].data();
        for (int node = 0; node < nNodes; ++node) {
            projectedField[node] += localField[node];
        }
    }

    return RayProjectStatus::Success;
}
