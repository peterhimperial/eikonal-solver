#ifndef GRID_2D_H
#define GRID_2D_H

#include <cstddef>

namespace eikonal {

struct Grid2D {
    int nx;
    int ny;
    double dx;
    double cx;
    double cy;

    std::size_t nodeCount() const noexcept {
        return static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    }

    double minX() const noexcept {
        return cx - static_cast<double>(nx - 1) * dx / 2.;
    }

    double maxX() const noexcept {
        return cx + static_cast<double>(nx - 1) * dx / 2.;
    }

    double minY() const noexcept {
        return cy - static_cast<double>(ny - 1) * dx / 2.;
    }

    double maxY() const noexcept {
        return cy + static_cast<double>(ny - 1) * dx / 2.;
    }

    double xCoordinate(int index) const noexcept {
        return cx + (static_cast<double>(index) -
                     static_cast<double>(nx - 1) / 2.) * dx;
    }

    double yCoordinate(int index) const noexcept {
        return cy + (static_cast<double>(index) -
                     static_cast<double>(ny - 1) / 2.) * dx;
    }

    bool contains(double x, double y) const noexcept {
        return x >= minX() && x <= maxX() &&
               y >= minY() && y <= maxY();
    }
};

// Validate grid geometry shared by all language interfaces.
// Throws std::invalid_argument if the grid is invalid.
void validateGrid(const Grid2D& grid);

// Validate a coordinate against the node-centred grid extent.
// Throws std::invalid_argument if the coordinate is invalid or outside the grid.
void validatePoint(const Grid2D& grid, double x, double y,
                   const char* description);

} // namespace eikonal

#endif // GRID_2D_H
