#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "eikonalField.h"
#include "matrix.h"
#include "mex.h"

namespace {

void requireRealDouble(const mxArray* value, const char* id, const char* message) {
    if (!mxIsDouble(value) || mxIsComplex(value)) {
        mexErrMsgIdAndTxt(id, "%s", message);
    }
}

void requireRealScalar(const mxArray* value, const char* id, const char* message) {
    requireRealDouble(value, id, message);
    if (mxGetNumberOfElements(value) != 1) {
        mexErrMsgIdAndTxt(id, "%s", message);
    }
}

void requireVector(const mxArray* value, const char* id, const char* message) {
    requireRealDouble(value, id, message);
    if (mxGetNumberOfDimensions(value) > 2 ||
        (mxGetM(value) != 1 && mxGetN(value) != 1)) {
        mexErrMsgIdAndTxt(id, "%s", message);
    }
}

const char* solverStatusMessage(eikonal::SolveStatus status) {
    switch (status) {
    case eikonal::SolveStatus::Success:
        return "";
    case eikonal::SolveStatus::NoSourceNodes:
        return "No source nodes could be initialised.";
    case eikonal::SolveStatus::NoKnownNeighbours:
        return "Fast marching update found no accepted upwind neighbour.";
    case eikonal::SolveStatus::IterationLimit:
        return "Fast marching exceeded its iteration limit.";
    case eikonal::SolveStatus::QuadraticFailure:
        return "Fast marching quadratic update failed.";
    default:
        return "Unknown eikonal solver failure.";
    }
}

} // namespace

void mexFunction(int nlhs, mxArray* plhs[],
                 int nrhs, const mxArray* prhs[]) {
    // Inputs: slowness, s0, dx, cx, cy, sx, sy [, order]
    // s0 is retained for backwards compatibility but is not used by the solver.
    if (nrhs != 7 && nrhs != 8) {
        mexErrMsgIdAndTxt("eikonalField:nrhs",
                          "Seven or eight inputs required.");
    }
    if (nlhs != 1) {
        mexErrMsgIdAndTxt("eikonalField:nlhs",
                          "One output required.");
    }

    requireRealDouble(prhs[0], "eikonalField:slownessType",
                      "Slowness must be a real double matrix.");
    if (mxGetNumberOfDimensions(prhs[0]) != 2) {
        mexErrMsgIdAndTxt("eikonalField:slownessDimensions",
                          "Slowness must be a two-dimensional matrix.");
    }

    requireRealScalar(prhs[1], "eikonalField:s0",
                      "s0 must be a real scalar.");
    requireRealScalar(prhs[2], "eikonalField:dx",
                      "dx must be a real scalar.");
    requireRealScalar(prhs[3], "eikonalField:centre",
                      "cx and cy must be real scalars.");
    requireRealScalar(prhs[4], "eikonalField:centre",
                      "cx and cy must be real scalars.");
    requireVector(prhs[5], "eikonalField:sources",
                  "sx and sy must be real double vectors.");
    requireVector(prhs[6], "eikonalField:sources",
                  "sx and sy must be real double vectors.");

    const std::size_t nSources = mxGetNumberOfElements(prhs[5]);
    if (nSources == 0) {
        mexErrMsgIdAndTxt("eikonalField:sources",
                          "At least one source is required.");
    }
    if (mxGetNumberOfElements(prhs[6]) != nSources) {
        mexErrMsgIdAndTxt("eikonalField:sourceDimensions",
                          "sx and sy must contain the same number of sources.");
    }

    // Read s0 only to preserve and validate the historical calling convention.
    // It is not used by the numerical solver.
    (void)mxGetScalar(prhs[1]);

    const double dx = mxGetScalar(prhs[2]);
    const double cx = mxGetScalar(prhs[3]);
    const double cy = mxGetScalar(prhs[4]);
    const double* slowness = mxGetPr(prhs[0]);
    const double* sourceX = mxGetPr(prhs[5]);
    const double* sourceY = mxGetPr(prhs[6]);

    eikonal::Order order = eikonal::Order::Second;
    if (nrhs == 8) {
        requireRealScalar(prhs[7], "eikonalField:order",
                          "Order must be a real scalar with value 1 or 2.");
        const double orderValue = mxGetScalar(prhs[7]);
        if (orderValue == 1.) {
            order = eikonal::Order::First;
        } else if (orderValue == 2.) {
            order = eikonal::Order::Second;
        } else {
            mexErrMsgIdAndTxt("eikonalField:order",
                              "Order must be 1 or 2.");
        }
    }

    const mwSize nxSize = mxGetM(prhs[0]);
    const mwSize nySize = mxGetN(prhs[0]);
    if (nxSize > static_cast<mwSize>(std::numeric_limits<int>::max()) ||
        nySize > static_cast<mwSize>(std::numeric_limits<int>::max())) {
        mexErrMsgIdAndTxt("eikonalField:slownessDimensions",
                          "Slowness grid dimensions are too large for this solver.");
    }
    const int nx = static_cast<int>(nxSize);
    const int ny = static_cast<int>(nySize);
    const eikonal::Grid2D grid{nx, ny, dx, cx, cy};

    try {
        eikonal::validateSlowness(grid, slowness);
        for (std::size_t source = 0; source < nSources; ++source) {
            eikonal::validateSource(grid, sourceX[source], sourceY[source]);
        }
    } catch (const std::invalid_argument& error) {
        mexErrMsgIdAndTxt("eikonalField:invalidInput", "%s", error.what());
    }

    const mwSize dims[3] = {
        static_cast<mwSize>(nx),
        static_cast<mwSize>(ny),
        static_cast<mwSize>(nSources)
    };
    plhs[0] = mxCreateNumericArray(3, dims, mxDOUBLE_CLASS, mxREAL);
    double* allFields = mxGetPr(plhs[0]);

    std::vector<eikonal::SolveStatus> status(
        nSources, eikonal::SolveStatus::Success);

    #pragma omp parallel for schedule(dynamic)
    for (mwIndex source = 0; source < static_cast<mwIndex>(nSources); ++source) {
        double* output = allFields + static_cast<std::size_t>(nx) * ny * source;
        status[source] = eikonal::solve(grid, slowness,
                                        sourceX[source], sourceY[source],
                                        output, order);
    }

    for (std::size_t source = 0; source < nSources; ++source) {
        if (status[source] != eikonal::SolveStatus::Success) {
            mexErrMsgIdAndTxt("eikonalField:solverFailure",
                              "Source %d failed: %s",
                              static_cast<int>(source + 1),
                              solverStatusMessage(status[source]));
        }
    }
}
