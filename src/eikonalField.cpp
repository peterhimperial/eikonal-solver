#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include <omp.h>

#include "eikonalField.h"
#include "indexedMinHeap.h"

namespace eikonal {

namespace {

enum class NodeState {
    Unset = 0,
    Trial = 1,
    Accepted = 10,
    Source = 20
};

enum class UpwindDirection {
    None = 0,
    Positive = 1,
    Negative = 2
};

constexpr double kUnsetTravelTime = 1e40;
bool isKnown(NodeState state) {
    return state == NodeState::Accepted || state == NodeState::Source;
}

struct AxisBracket {
    int lower;
    int upper;
    double upperWeight;
};

AxisBracket bracketCoordinate(double coordinate, double minimum,
                              double spacing, int count) {
    const double fractionalIndex = (coordinate - minimum) / spacing;
    const double nearestIndex = std::round(fractionalIndex);
    const double snapTolerance =
        64. * std::numeric_limits<double>::epsilon() *
        std::max(1., std::fabs(fractionalIndex));

    if (std::fabs(fractionalIndex - nearestIndex) <= snapTolerance) {
        const int index = std::clamp(static_cast<int>(nearestIndex), 0, count - 1);
        return {index, index, 0.};
    }

    const int lower = std::clamp(static_cast<int>(std::floor(fractionalIndex)),
                                 0, count - 2);
    return {lower, lower + 1, fractionalIndex - static_cast<double>(lower)};
}

double interpolateSourceSlowness(const Grid2D& grid, const double* slowness,
                                 const AxisBracket& xBracket,
                                 const AxisBracket& yBracket) {
    const double wx = xBracket.upperWeight;
    const double wy = yBracket.upperWeight;
    const int x0 = xBracket.lower;
    const int x1 = xBracket.upper;
    const int y0 = yBracket.lower;
    const int y1 = yBracket.upper;

    const double s00 = slowness[x0 + y0 * grid.nx];
    const double s10 = slowness[x1 + y0 * grid.nx];
    const double s01 = slowness[x0 + y1 * grid.nx];
    const double s11 = slowness[x1 + y1 * grid.nx];

    return (1. - wx) * (1. - wy) * s00 +
           wx * (1. - wy) * s10 +
           (1. - wx) * wy * s01 +
           wx * wy * s11;
}

void validateOrder(Order order) {
    if (order != Order::First && order != Order::Second) {
        throw std::invalid_argument("Order must be first or second.");
    }
}

} // namespace

void validateSlowness(const Grid2D& grid, const double* slowness) {
    validateGrid(grid);
    if (slowness == nullptr) {
        throw std::invalid_argument("Slowness pointer must not be null.");
    }

    const int nNodes = static_cast<int>(grid.nodeCount());
    for (int node = 0; node < nNodes; ++node) {
        if (!std::isfinite(slowness[node]) || slowness[node] <= 0.) {
            throw std::invalid_argument(
                "Slowness values must all be finite and positive.");
        }
    }
}

void validateSource(const Grid2D& grid, double sourceX, double sourceY) {
    validatePoint(grid, sourceX, sourceY, "Source");
}

namespace {

SolveStatus solveUnchecked(const Grid2D& grid, const double* slowness,
                           double sourceX, double sourceY,
                           double* travelTimes, Order order) {
    const int nx = grid.nx;
    const int ny = grid.ny;
    const double dx = grid.dx;
    const int nNodes = nx * ny;
    for (int node = 0; node < nNodes; ++node) {
        travelTimes[node] = kUnsetTravelTime;
    }

    IndexedMinHeap heap(static_cast<std::size_t>(nNodes));
    std::vector<NodeState> state(static_cast<std::size_t>(nNodes), NodeState::Unset);

    const AxisBracket xBracket =
        bracketCoordinate(sourceX, grid.minX(), dx, nx);
    const AxisBracket yBracket =
        bracketCoordinate(sourceY, grid.minY(), dx, ny);
    const double sourceSlowness =
        interpolateSourceSlowness(grid, slowness, xBracket, yBracket);

    int xIndices[3];
    int yIndices[3];
    int nX = 0;
    int nY = 0;

    if (xBracket.lower == xBracket.upper) {
        for (int x = xBracket.lower - 1; x <= xBracket.lower + 1; ++x) {
            if (x >= 0 && x < nx) {
                xIndices[nX++] = x;
            }
        }
    } else {
        xIndices[nX++] = xBracket.lower;
        xIndices[nX++] = xBracket.upper;
    }

    if (yBracket.lower == yBracket.upper) {
        for (int y = yBracket.lower - 1; y <= yBracket.lower + 1; ++y) {
            if (y >= 0 && y < ny) {
                yIndices[nY++] = y;
            }
        }
    } else {
        yIndices[nY++] = yBracket.lower;
        yIndices[nY++] = yBracket.upper;
    }

    // Treat the slowness field as nodal data. Off-grid sources seed the
    // corners of their containing cell. If a source lies exactly on a grid
    // line, include the adjacent node on each side as a small local source
    // stencil; this reduces the point-source discretisation error without
    // allowing second-order stencils to use these fixed source values.
    for (int ix = 0; ix < nX; ++ix) {
        const int gridX = xIndices[ix];
        for (int iy = 0; iy < nY; ++iy) {
            const int gridY = yIndices[iy];
            const int node = gridX + gridY * nx;
            const double xPos = grid.xCoordinate(gridX);
            const double yPos = grid.yCoordinate(gridY);
            const double deltaX = xPos - sourceX;
            const double deltaY = yPos - sourceY;
            const double distance = std::sqrt(deltaX * deltaX + deltaY * deltaY);
            const double averageSlowness =
                0.5 * (sourceSlowness + slowness[node]);
            const double travelTime = distance * averageSlowness;

            travelTimes[node] = travelTime;
            state[node] = NodeState::Source;
            heap.insertOrUpdate(node, travelTime);
        }
    }

    if (heap.empty()) {
        return SolveStatus::NoSourceNodes;
    }

    int iteration = 0;
    do {
        ++iteration;

        if (heap.empty()) {
            break;
        }

        const IndexedMinHeap::Entry minTime = heap.popMin();
        const int trialX = minTime.node % nx;
        const int trialY = minTime.node / nx;
        // Source nodes are fixed initial conditions. Keep their Source state so
        // that they remain known, but second-order stencils continue to fall
        // back to first order in the immediate source region.
        if (state[minTime.node] != NodeState::Source) {
            state[minTime.node] = NodeState::Accepted;
        }

        // Guard against programming errors that could otherwise cause an infinite loop.
        if (iteration > nx * ny * 10) {
            return SolveStatus::IterationLimit;
        }

        for (int neighbour = 0; neighbour < 4; ++neighbour) {
            int updateX = trialX;
            int updateY = trialY;

            switch (neighbour) {
            case 0:
                ++updateX;
                break;
            case 1:
                ++updateY;
                break;
            case 2:
                --updateX;
                break;
            case 3:
                --updateY;
                break;
            default:
                break;
            }

            if (updateX >= nx || updateY >= ny || updateX < 0 || updateY < 0) {
                continue;
            }

            const int node = updateX + updateY * nx;
            if (travelTimes[node] < minTime.value ||
                state[node] == NodeState::Source ||
                state[node] == NodeState::Accepted) {
                continue;
            }

            double xFirst = 0;
            double yFirst = 0;
            double xSecond = 0;
            double ySecond = 0;
            bool useSecondX = false;
            bool useSecondY = false;
            UpwindDirection xUpwind = UpwindDirection::None;
            UpwindDirection yUpwind = UpwindDirection::None;

            // Choose the upwind side using only fixed/accepted values. Trial
            // values must not be used in a fast-marching stencil: the causality
            // of the method relies on updates depending only on known values.
            if (updateX + 1 < nx && isKnown(state[node + 1])) {
                xUpwind = UpwindDirection::Positive;
            }
            if (updateX - 1 >= 0 && isKnown(state[node - 1])) {
                if (xUpwind == UpwindDirection::Positive) {
                    if (travelTimes[node - 1] <= travelTimes[node + 1]) {
                        xUpwind = UpwindDirection::Negative;
                    }
                } else {
                    xUpwind = UpwindDirection::Negative;
                }
            }

            if (updateY + 1 < ny && isKnown(state[node + nx])) {
                yUpwind = UpwindDirection::Positive;
            }
            if (updateY - 1 >= 0 && isKnown(state[node - nx])) {
                if (yUpwind == UpwindDirection::Positive) {
                    if (travelTimes[node - nx] <= travelTimes[node + nx]) {
                        yUpwind = UpwindDirection::Negative;
                    }
                } else {
                    yUpwind = UpwindDirection::Negative;
                }
            }

            if (xUpwind == UpwindDirection::Positive) {
                xFirst = -2. * travelTimes[node + 1];
                if (updateX + 2 < nx &&
                    isKnown(state[node + 2]) &&
                    order == Order::Second &&
                    state[node + 2] != NodeState::Source &&
                    state[node + 1] != NodeState::Source &&
                    travelTimes[node + 2] < travelTimes[node + 1]) {
                    useSecondX = true;
                    xSecond = -4. * travelTimes[node + 1] + travelTimes[node + 2];
                }
            }

            if (xUpwind == UpwindDirection::Negative) {
                xFirst = -2. * travelTimes[node - 1];
                if (updateX - 2 >= 0 &&
                    isKnown(state[node - 2]) &&
                    order == Order::Second &&
                    state[node - 2] != NodeState::Source &&
                    state[node - 1] != NodeState::Source &&
                    travelTimes[node - 2] < travelTimes[node - 1]) {
                    useSecondX = true;
                    xSecond = -4. * travelTimes[node - 1] + travelTimes[node - 2];
                }
            }

            if (yUpwind == UpwindDirection::Positive) {
                yFirst = -2. * travelTimes[node + nx];
                if (updateY + 2 < ny &&
                    isKnown(state[node + 2 * nx]) &&
                    order == Order::Second &&
                    state[node + 2 * nx] != NodeState::Source &&
                    state[node + nx] != NodeState::Source &&
                    travelTimes[node + 2 * nx] < travelTimes[node + nx]) {
                    useSecondY = true;
                    ySecond = -4. * travelTimes[node + nx] + travelTimes[node + 2 * nx];
                }
            }

            if (yUpwind == UpwindDirection::Negative) {
                yFirst = -2. * travelTimes[node - nx];
                if (updateY - 2 >= 0 &&
                    isKnown(state[node - 2 * nx]) &&
                    order == Order::Second &&
                    state[node - 2 * nx] != NodeState::Source &&
                    state[node - nx] != NodeState::Source &&
                    travelTimes[node - 2 * nx] < travelTimes[node - nx]) {
                    useSecondY = true;
                    ySecond = -4. * travelTimes[node - nx] + travelTimes[node - 2 * nx];
                }
            }

            if (xUpwind == UpwindDirection::None && yUpwind == UpwindDirection::None) {
                return SolveStatus::NoKnownNeighbours;
            }

            double newValue = 0;
            double xTerm = useSecondX ? xSecond : xFirst;
            double yTerm = useSecondY ? ySecond : yFirst;
            const double slownessTerm = 2 * dx * slowness[node];

            if (yUpwind == UpwindDirection::None) {
                newValue = (slownessTerm - xTerm) /
                           (2. + static_cast<double>(useSecondX));
            } else if (xUpwind == UpwindDirection::None) {
                newValue = (slownessTerm - yTerm) /
                           (2. + static_cast<double>(useSecondY));
            } else {
                int quadraticIteration = 0;
                while (newValue == 0.) {
                    ++quadraticIteration;

                    const double xCoefficient =
                        2. + static_cast<double>(useSecondX);
                    const double yCoefficient =
                        2. + static_cast<double>(useSecondY);
                    const double a = xCoefficient * xCoefficient +
                                     yCoefficient * yCoefficient;
                    const double b = 2 * (xCoefficient * xTerm +
                                          yCoefficient * yTerm);
                    const double c = xTerm * xTerm + yTerm * yTerm -
                                     slownessTerm * slownessTerm;

                    if (b * b < 4 * a * c) {
                        if (useSecondX) {
                            xTerm = xFirst;
                            useSecondX = false;
                        } else if (useSecondY) {
                            yTerm = yFirst;
                            useSecondY = false;
                        } else if (std::fabs(xTerm - yTerm) > slownessTerm) {
                            // The two directional values are too far apart for
                            // the two-dimensional update, so use one direction.
                            if (xTerm > yTerm) {
                                newValue = (slownessTerm - xTerm) / xCoefficient;
                            } else {
                                newValue = (slownessTerm - yTerm) / yCoefficient;
                            }
                            break;
                        } else {
                            return SolveStatus::QuadraticFailure;
                        }
                    } else {
                        newValue = (-b + std::sqrt(b * b - 4 * a * c)) / 2 / a;
                    }

                    if (quadraticIteration > 5) {
                        return SolveStatus::QuadraticFailure;
                    }
                }
            }

            heap.insertOrUpdate(node, newValue);
            travelTimes[node] = newValue;
            state[node] = NodeState::Trial;
        }
    } while (true);

    return SolveStatus::Success;
}

} // namespace

SolveStatus solve(const Grid2D& grid, const double* slowness,
                  double sourceX, double sourceY,
                  double* travelTimes, Order order) {
    validateSlowness(grid, slowness);
    validateSource(grid, sourceX, sourceY);
    if (travelTimes == nullptr) {
        throw std::invalid_argument("Output pointer must not be null.");
    }
    validateOrder(order);
    return solveUnchecked(
        grid, slowness, sourceX, sourceY, travelTimes, order);
}

BatchSolveResult solveMany(const Grid2D& grid, const double* slowness,
                           const double* sourceX, const double* sourceY,
                           int nSources, double* travelTimes, Order order) {
    validateSlowness(grid, slowness);
    if (sourceX == nullptr || sourceY == nullptr || travelTimes == nullptr) {
        throw std::invalid_argument("Source and output pointers must not be null.");
    }
    if (nSources < 1) {
        throw std::invalid_argument("At least one source is required.");
    }
    validateOrder(order);

    for (int source = 0; source < nSources; ++source) {
        validateSource(grid, sourceX[source], sourceY[source]);
    }

    std::vector<SolveStatus> status(
        static_cast<std::size_t>(nSources), SolveStatus::Success);
    const std::size_t nNodes = grid.nodeCount();

    #pragma omp parallel for schedule(dynamic)
    for (int source = 0; source < nSources; ++source) {
        status[static_cast<std::size_t>(source)] = solveUnchecked(
            grid, slowness, sourceX[source], sourceY[source],
            travelTimes + nNodes * static_cast<std::size_t>(source), order);
    }

    for (int source = 0; source < nSources; ++source) {
        if (status[static_cast<std::size_t>(source)] != SolveStatus::Success) {
            return {status[static_cast<std::size_t>(source)], source};
        }
    }
    return {SolveStatus::Success, -1};
}

} // namespace eikonal
