#include <limits>
#include <stdexcept>
#include <string>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include "eikonalField.h"
#include "rayProject.h"

namespace py = pybind11;

namespace {

using FortranInput = py::array_t<
    double, py::array::f_style | py::array::forcecast>;
using FortranOutput = py::array_t<double, py::array::f_style>;

int checkedDimension(py::ssize_t value, const char* description) {
    if (value < 0 ||
        value > static_cast<py::ssize_t>(std::numeric_limits<int>::max())) {
        throw std::invalid_argument(
            std::string(description) + " is too large for this solver.");
    }
    return static_cast<int>(value);
}

eikonal::Order parseOrder(int order) {
    if (order == 1) {
        return eikonal::Order::First;
    }
    if (order == 2) {
        return eikonal::Order::Second;
    }
    throw std::invalid_argument("order must be 1 or 2.");
}

const char* solveStatusMessage(eikonal::SolveStatus status) {
    switch (status) {
    case eikonal::SolveStatus::Success:
        return "";
    case eikonal::SolveStatus::NoSourceNodes:
        return "No source nodes could be initialised.";
    case eikonal::SolveStatus::NoKnownNeighbours:
        return "A trial node had no accepted neighbours.";
    case eikonal::SolveStatus::IterationLimit:
        return "The eikonal solver exceeded its iteration limit.";
    case eikonal::SolveStatus::QuadraticFailure:
        return "The local eikonal update failed.";
    default:
        return "Unknown eikonal solver failure.";
    }
}

const char* projectionStatusMessage(eikonal::ProjectionStatus status) {
    switch (status) {
    case eikonal::ProjectionStatus::Success:
        return "";
    case eikonal::ProjectionStatus::ZeroGradient:
        return "A ray encountered a zero or invalid travel-time gradient.";
    case eikonal::ProjectionStatus::RayLeftGrid:
        return "A ray left the travel-time grid while tracing towards its source.";
    case eikonal::ProjectionStatus::IterationLimit:
        return "Ray tracing exceeded its iteration limit.";
    default:
        return "Unknown ray-projection failure.";
    }
}

void solveInto(FortranInput slowness, double dx, double cx, double cy,
               FortranInput sources, int order, FortranOutput output) {
    if (slowness.ndim() != 2) {
        throw std::invalid_argument("slowness must have shape (nx, ny).");
    }
    if (sources.ndim() != 2 || sources.shape(1) != 2 || sources.shape(0) < 1) {
        throw std::invalid_argument("sources must have shape (n_sources, 2).");
    }

    const int nx = checkedDimension(slowness.shape(0), "nx");
    const int ny = checkedDimension(slowness.shape(1), "ny");
    const int nSources = checkedDimension(sources.shape(0), "n_sources");

    if (output.ndim() != 3 ||
        output.shape(0) != slowness.shape(0) ||
        output.shape(1) != slowness.shape(1) ||
        output.shape(2) != sources.shape(0)) {
        throw std::invalid_argument(
            "output must have shape (nx, ny, n_sources).");
    }
    if (!output.writeable()) {
        throw std::invalid_argument("output must be writeable.");
    }

    const eikonal::Grid2D grid{nx, ny, dx, cx, cy};
    const double* sourceData = sources.data();
    const double* sourceX = sourceData;
    const double* sourceY = sourceData + nSources;

    eikonal::BatchSolveResult result{eikonal::SolveStatus::Success, -1};
    {
        py::gil_scoped_release release;
        result = eikonal::solveMany(
            grid, slowness.data(), sourceX, sourceY, nSources,
            output.mutable_data(), parseOrder(order));
    }

    if (result.status != eikonal::SolveStatus::Success) {
        throw std::runtime_error(
            "Source " + std::to_string(result.sourceIndex) +
            " failed: " + solveStatusMessage(result.status));
    }
}

void projectRaysInto(FortranInput travelTimes, double dx,
                     double cx, double cy,
                     FortranInput sources, FortranInput receivers,
                     FortranInput residuals, double ds,
                     FortranOutput output) {
    if (travelTimes.ndim() != 3) {
        throw std::invalid_argument(
            "travel_times must have shape (nx, ny, n_sources).");
    }
    if (sources.ndim() != 2 || sources.shape(1) != 2 || sources.shape(0) < 1) {
        throw std::invalid_argument("sources must have shape (n_sources, 2).");
    }
    if (receivers.ndim() != 2 || receivers.shape(1) != 2 ||
        receivers.shape(0) < 1) {
        throw std::invalid_argument(
            "receivers must have shape (n_receivers, 2).");
    }

    const int nx = checkedDimension(travelTimes.shape(0), "nx");
    const int ny = checkedDimension(travelTimes.shape(1), "ny");
    const int nSources = checkedDimension(sources.shape(0), "n_sources");
    const int nReceivers = checkedDimension(receivers.shape(0), "n_receivers");

    if (travelTimes.shape(2) != sources.shape(0)) {
        throw std::invalid_argument(
            "The source-last travel-time dimension must equal n_sources.");
    }
    if (residuals.ndim() != 2 ||
        residuals.shape(0) != receivers.shape(0) ||
        residuals.shape(1) != sources.shape(0)) {
        throw std::invalid_argument(
            "residuals must have shape (n_receivers, n_sources).");
    }
    if (output.ndim() != 2 ||
        output.shape(0) != travelTimes.shape(0) ||
        output.shape(1) != travelTimes.shape(1)) {
        throw std::invalid_argument("output must have shape (nx, ny).");
    }
    if (!output.writeable()) {
        throw std::invalid_argument("output must be writeable.");
    }

    const double* sourceData = sources.data();
    const double* receiverData = receivers.data();
    const eikonal::Grid2D grid{nx, ny, dx, cx, cy};

    eikonal::ProjectionStatus status = eikonal::ProjectionStatus::Success;
    {
        py::gil_scoped_release release;
        status = eikonal::projectRays(
            grid, ds,
            travelTimes.data(), nSources,
            sourceData, sourceData + nSources, nSources,
            receiverData, receiverData + nReceivers, nReceivers,
            residuals.data(), output.mutable_data());
    }

    if (status != eikonal::ProjectionStatus::Success) {
        throw std::runtime_error(projectionStatusMessage(status));
    }
}

} // namespace

PYBIND11_MODULE(_core, module) {
    module.doc() = "C++ kernels for eikonal_solver";

    module.def(
        "solve_into", &solveInto,
        py::arg("slowness"), py::arg("dx"), py::arg("cx"), py::arg("cy"),
        py::arg("sources"), py::arg("order"), py::arg("output"));

    module.def(
        "project_rays_into", &projectRaysInto,
        py::arg("travel_times"), py::arg("dx"),
        py::arg("cx"), py::arg("cy"),
        py::arg("sources"), py::arg("receivers"),
        py::arg("residuals"), py::arg("ds"), py::arg("output"));
}
