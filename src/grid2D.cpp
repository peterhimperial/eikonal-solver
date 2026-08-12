#include "grid2D.h"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace eikonal {

void validateGrid(const Grid2D& grid) {
    if (grid.nx < 2 || grid.ny < 2) {
        throw std::invalid_argument("Grid must be at least 2 by 2.");
    }
    if (grid.nodeCount() >
        static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::invalid_argument("Grid contains too many nodes.");
    }
    if (!std::isfinite(grid.dx) || grid.dx <= 0.) {
        throw std::invalid_argument("Grid spacing dx must be finite and positive.");
    }
    if (!std::isfinite(grid.cx) || !std::isfinite(grid.cy)) {
        throw std::invalid_argument("Grid centre coordinates must be finite.");
    }
}

void validatePoint(const Grid2D& grid, double x, double y,
                   const char* description) {
    if (!std::isfinite(x) || !std::isfinite(y)) {
        throw std::invalid_argument(std::string(description) +
                                    " coordinates must be finite.");
    }
    if (!grid.contains(x, y)) {
        throw std::invalid_argument(std::string(description) +
                                    " lies outside the grid.");
    }
}

} // namespace eikonal
