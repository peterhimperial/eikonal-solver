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

void requireTwoElementVector(const mxArray* value, const char* id,
                             const char* message) {
    requireRealDouble(value, id, message);
    if (mxGetNumberOfDimensions(value) > 2 ||
        mxGetNumberOfElements(value) != 2 ||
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
    // Inputs: slowness, dx, centre, sources [, order]
    // centre is [cx cy]; sources is an nSources-by-2 array [sx sy].
    if (nrhs != 4 && nrhs != 5) {
        mexErrMsgIdAndTxt("eikonalField:nrhs",
                          "Four or five inputs required.");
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

    requireRealScalar(prhs[1], "eikonalField:dx",
                      "dx must be a real scalar.");
    requireTwoElementVector(prhs[2], "eikonalField:centre",
                            "Centre must be a real two-element vector [cx cy].");

    requireRealDouble(prhs[3], "eikonalField:sources",
                      "Sources must be a real double n-by-2 matrix [sx sy].");
    if (mxGetNumberOfDimensions(prhs[3]) != 2 || mxGetN(prhs[3]) != 2) {
        mexErrMsgIdAndTxt("eikonalField:sourceDimensions",
                          "Sources must be an n-by-2 matrix [sx sy].");
    }

    const std::size_t nSources = mxGetM(prhs[3]);
    if (nSources == 0) {
        mexErrMsgIdAndTxt("eikonalField:sources",
                          "At least one source is required.");
    }

    const double dx = mxGetScalar(prhs[1]);
    const double* centre = mxGetPr(prhs[2]);
    const double cx = centre[0];
    const double cy = centre[1];
    const double* slowness = mxGetPr(prhs[0]);
    const double* sources = mxGetPr(prhs[3]);
    const double* sourceX = sources;
    const double* sourceY = sources + nSources;

    eikonal::Order order = eikonal::Order::Second;
    if (nrhs == 5) {
        requireRealScalar(prhs[4], "eikonalField:order",
                          "Order must be a real scalar with value 1 or 2.");
        const double orderValue = mxGetScalar(prhs[4]);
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
