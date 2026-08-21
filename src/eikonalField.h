#ifndef EIKONAL_FIELD_H
#define EIKONAL_FIELD_H

#include "grid2D.h"

namespace eikonal {

enum class Order {
    First = 1,
    Second = 2
};

enum class SolveStatus {
    Success = 0,
    NoSourceNodes,
    NoKnownNeighbours,
    IterationLimit,
    QuadraticFailure
};

struct BatchSolveResult {
    SolveStatus status;
    int sourceIndex;
};

// Validate slowness values on an already-defined grid.
// Throws std::invalid_argument if an input is invalid.
void validateSlowness(const Grid2D& grid, const double* slowness);

// Validate a source position against the node-centred grid extent.
// Throws std::invalid_argument if the source is invalid or outside the grid.
void validateSource(const Grid2D& grid, double sourceX, double sourceY);

// Solve one travel-time field. The grid, slowness field, source, output
// pointer and order are validated before the numerical solve.
SolveStatus solve(const Grid2D& grid, const double* slowness,
                  double sourceX, double sourceY,
                  double* travelTimes,
                  Order order = Order::Second);

// Solve independent travel-time fields for multiple sources. Output fields are
// source-last: field(ix, iy, source) is stored at
// ix + nx * (iy + ny * source). sourceX and sourceY each contain nSources
// values. Inputs are validated once before the sources are solved in parallel;
// sourceIndex is zero-based and is -1 on success.
BatchSolveResult solveMany(const Grid2D& grid, const double* slowness,
                           const double* sourceX, const double* sourceY,
                           int nSources, double* travelTimes,
                           Order order = Order::Second);

} // namespace eikonal

#endif // EIKONAL_FIELD_H
