#include <limits>
#include <stdexcept>

#include "rayProject.h"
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

void requirePointArray(const mxArray* value, const char* id,
                       const char* message) {
    requireRealDouble(value, id, message);
    if (mxGetNumberOfDimensions(value) != 2 || mxGetN(value) != 2 ||
        mxGetM(value) == 0) {
        mexErrMsgIdAndTxt(id, "%s", message);
    }
}

const char* statusMessage(eikonal::ProjectionStatus status) {
    switch (status) {
    case eikonal::ProjectionStatus::Success:
        return "";
    case eikonal::ProjectionStatus::ZeroGradient:
        return "Ray encountered a zero or invalid travel-time gradient.";
    case eikonal::ProjectionStatus::RayLeftGrid:
        return "Ray left the travel-time grid while tracing towards its source.";
    case eikonal::ProjectionStatus::IterationLimit:
        return "Ray tracing exceeded its iteration limit.";
    default:
        return "Unknown ray-projection failure.";
    }
}

} // namespace

void mexFunction(int nlhs, mxArray* plhs[],
                 int nrhs, const mxArray* prhs[]) {
    // Inputs: travelTimes, dx, centre, sources, receivers, residuals, ds
    // Spatial arrays are x-first: travelTimes(ix, iy, source).
    // centre is [cx cy]; sources and receivers are n-by-2 arrays [x y].
    if (nrhs != 7) {
        mexErrMsgIdAndTxt("rayProject:nrhs", "Seven inputs required.");
    }
    if (nlhs != 1) {
        mexErrMsgIdAndTxt("rayProject:nlhs", "One output required.");
    }

    requireRealDouble(prhs[0], "rayProject:travelTimesType",
                      "Travel-time fields must be a real double array.");
    const mwSize nDimensions = mxGetNumberOfDimensions(prhs[0]);
    if (nDimensions < 2 || nDimensions > 3) {
        mexErrMsgIdAndTxt("rayProject:travelTimesDimensions",
                          "Travel-time fields must have size nx-by-ny or nx-by-ny-by-nSources.");
    }

    requireRealScalar(prhs[1], "rayProject:dx", "dx must be a real scalar.");
    requireTwoElementVector(prhs[2], "rayProject:centre",
                            "Centre must be a real two-element vector [cx cy].");
    requirePointArray(prhs[3], "rayProject:sourceDimensions",
                      "Sources must be a non-empty nSources-by-2 matrix [x y].");
    requirePointArray(prhs[4], "rayProject:receiverDimensions",
                      "Receivers must be a non-empty nReceivers-by-2 matrix [x y].");
    requireRealDouble(prhs[5], "rayProject:residualType",
                      "Residuals must be a real double matrix.");
    if (mxGetNumberOfDimensions(prhs[5]) != 2) {
        mexErrMsgIdAndTxt("rayProject:residualDimensions",
                          "Residuals must have size nReceivers-by-nSources.");
    }
    requireRealScalar(prhs[6], "rayProject:ds", "ds must be a real scalar.");

    const mwSize* dimensions = mxGetDimensions(prhs[0]);
    const mwSize nxSize = dimensions[0];
    const mwSize nySize = dimensions[1];
    const mwSize nSourcesSize = mxGetM(prhs[3]);
    const mwSize nReceiversSize = mxGetM(prhs[4]);
    const mwSize nTravelFieldsSize = nDimensions < 3 ? 1 : dimensions[2];

    if (nxSize > static_cast<mwSize>(std::numeric_limits<int>::max()) ||
        nySize > static_cast<mwSize>(std::numeric_limits<int>::max()) ||
        nSourcesSize > static_cast<mwSize>(std::numeric_limits<int>::max()) ||
        nReceiversSize > static_cast<mwSize>(std::numeric_limits<int>::max())) {
        mexErrMsgIdAndTxt("rayProject:dimensions",
                          "Array dimensions are too large for this solver.");
    }

    if (nTravelFieldsSize != nSourcesSize) {
        mexErrMsgIdAndTxt("rayProject:travelTimesDimensions",
                          "The source-last travel-time dimension must equal nSources.");
    }
    if (mxGetM(prhs[5]) != nReceiversSize || mxGetN(prhs[5]) != nSourcesSize) {
        mexErrMsgIdAndTxt("rayProject:residualDimensions",
                          "Residuals must have size nReceivers-by-nSources.");
    }

    const int nx = static_cast<int>(nxSize);
    const int ny = static_cast<int>(nySize);
    const int nSources = static_cast<int>(nSourcesSize);
    const int nReceivers = static_cast<int>(nReceiversSize);
    const double dx = mxGetScalar(prhs[1]);
    const double* centre = mxGetPr(prhs[2]);
    const eikonal::Grid2D grid{nx, ny, dx, centre[0], centre[1]};

    const double* sources = mxGetPr(prhs[3]);
    const double* sourceX = sources;
    const double* sourceY = sources + nSources;
    const double* receivers = mxGetPr(prhs[4]);
    const double* receiverX = receivers;
    const double* receiverY = receivers + nReceivers;

    plhs[0] = mxCreateDoubleMatrix(nxSize, nySize, mxREAL);

    try {
        const eikonal::ProjectionStatus status = eikonal::projectRays(
            grid, mxGetScalar(prhs[6]),
            mxGetPr(prhs[0]), nSources,
            sourceX, sourceY, nSources,
            receiverX, receiverY, nReceivers,
            mxGetPr(prhs[5]), mxGetPr(plhs[0]));

        if (status != eikonal::ProjectionStatus::Success) {
            mexErrMsgIdAndTxt("rayProject:solver", "%s", statusMessage(status));
        }
    } catch (const std::invalid_argument& error) {
        mexErrMsgIdAndTxt("rayProject:invalidInput", "%s", error.what());
    } catch (const std::exception& error) {
        mexErrMsgIdAndTxt("rayProject:runtime", "%s", error.what());
    }
}
