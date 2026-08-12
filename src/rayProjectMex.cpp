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

void requireVector(const mxArray* value, const char* id, const char* message) {
    requireRealDouble(value, id, message);
    if (mxGetNumberOfDimensions(value) > 2 ||
        (mxGetM(value) != 1 && mxGetN(value) != 1)) {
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
    // Inputs: dist, dx, cx, cy, ds, sx, sy, rx, ry, projMat
    if (nrhs != 10) {
        mexErrMsgIdAndTxt("rayProject:nrhs", "Ten inputs required.");
    }
    if (nlhs != 1) {
        mexErrMsgIdAndTxt("rayProject:nlhs", "One output required.");
    }

    requireRealDouble(prhs[0], "rayProject:distType",
                      "Travel-time fields must be a real double array.");
    const mwSize nDimensions = mxGetNumberOfDimensions(prhs[0]);
    if (nDimensions < 2 || nDimensions > 3) {
        mexErrMsgIdAndTxt("rayProject:distDimensions",
                          "Travel-time fields must be a 2-D or 3-D array.");
    }

    requireRealScalar(prhs[1], "rayProject:dx", "dx must be a real scalar.");
    requireRealScalar(prhs[2], "rayProject:cx", "cx must be a real scalar.");
    requireRealScalar(prhs[3], "rayProject:cy", "cy must be a real scalar.");
    requireRealScalar(prhs[4], "rayProject:ds", "ds must be a real scalar.");
    requireVector(prhs[5], "rayProject:sx", "sx must be a real double vector.");
    requireVector(prhs[6], "rayProject:sy", "sy must be a real double vector.");
    requireVector(prhs[7], "rayProject:rx", "rx must be a real double vector.");
    requireVector(prhs[8], "rayProject:ry", "ry must be a real double vector.");
    requireRealDouble(prhs[9], "rayProject:projMatType",
                      "projMat must be a real double matrix.");
    if (mxGetNumberOfDimensions(prhs[9]) != 2) {
        mexErrMsgIdAndTxt("rayProject:projMatDimensions",
                          "projMat must be a two-dimensional matrix.");
    }

    const mwSize* dimensions = mxGetDimensions(prhs[0]);
    const int nx = static_cast<int>(dimensions[0]);
    const int ny = static_cast<int>(dimensions[1]);
    const double dx = mxGetScalar(prhs[1]);
    const double cx = mxGetScalar(prhs[2]);
    const double cy = mxGetScalar(prhs[3]);
    const eikonal::Grid2D grid{nx, ny, dx, cx, cy};
    const int nTravelFields = nDimensions < 3 ? 1 : static_cast<int>(dimensions[2]);
    const int nSources = static_cast<int>(mxGetNumberOfElements(prhs[5]));
    const int nReceivers = static_cast<int>(mxGetNumberOfElements(prhs[7]));

    if (mxGetNumberOfElements(prhs[6]) != static_cast<mwSize>(nSources)) {
        mexErrMsgIdAndTxt("rayProject:sourceDimensions",
                          "sx and sy must contain the same number of elements.");
    }
    if (mxGetNumberOfElements(prhs[8]) != static_cast<mwSize>(nReceivers)) {
        mexErrMsgIdAndTxt("rayProject:receiverDimensions",
                          "rx and ry must contain the same number of elements.");
    }
    if (mxGetM(prhs[9]) != static_cast<mwSize>(nReceivers) ||
        mxGetN(prhs[9]) != static_cast<mwSize>(nSources)) {
        mexErrMsgIdAndTxt("rayProject:projMatDimensions",
                          "projMat must have size nReceivers by nSources.");
    }

    plhs[0] = mxCreateDoubleMatrix(nx, ny, mxREAL);

    try {
        const eikonal::ProjectionStatus status = eikonal::projectRays(
            grid, mxGetScalar(prhs[4]),
            mxGetPr(prhs[0]), nTravelFields,
            mxGetPr(prhs[5]), mxGetPr(prhs[6]), nSources,
            mxGetPr(prhs[7]), mxGetPr(prhs[8]), nReceivers,
            mxGetPr(prhs[9]), mxGetPr(plhs[0]));

        if (status != eikonal::ProjectionStatus::Success) {
            mexErrMsgIdAndTxt("rayProject:solver", "%s", statusMessage(status));
        }
    } catch (const std::invalid_argument& error) {
        mexErrMsgIdAndTxt("rayProject:invalidInput", "%s", error.what());
    } catch (const std::exception& error) {
        mexErrMsgIdAndTxt("rayProject:runtime", "%s", error.what());
    }
}
