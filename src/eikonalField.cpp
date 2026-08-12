#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "eikonalField.h"
#include "indexedMinHeap.h"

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
constexpr double kSourceTolerance = 1e-3;

bool isKnown(NodeState state) {
    return state == NodeState::Accepted || state == NodeState::Source;
}

} // namespace

void validateEikonalGrid(int nx, int ny, double dx, double cx, double cy,
                         const double* slowness) {
    if (nx < 2 || ny < 2) {
        throw std::invalid_argument("Slowness grid must be at least 2 by 2.");
    }
    if (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) >
        static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::invalid_argument("Slowness grid contains too many nodes.");
    }
    if (!std::isfinite(dx) || dx <= 0.) {
        throw std::invalid_argument("Grid spacing dx must be finite and positive.");
    }
    if (!std::isfinite(cx) || !std::isfinite(cy)) {
        throw std::invalid_argument("Grid centre coordinates must be finite.");
    }
    if (slowness == nullptr) {
        throw std::invalid_argument("Slowness pointer must not be null.");
    }

    const int nNodes = nx * ny;
    for (int node = 0; node < nNodes; ++node) {
        if (!std::isfinite(slowness[node]) || slowness[node] <= 0.) {
            throw std::invalid_argument(
                "Slowness values must all be finite and positive.");
        }
    }
}

void validateEikonalSource(int nx, int ny, double dx, double cx, double cy,
                           double sourceX, double sourceY) {
    if (!std::isfinite(sourceX) || !std::isfinite(sourceY)) {
        throw std::invalid_argument("Source coordinates must be finite.");
    }

    const double halfWidth = static_cast<double>(nx - 1) * dx / 2.;
    const double halfHeight = static_cast<double>(ny - 1) * dx / 2.;
    const double minX = cx - halfWidth;
    const double maxX = cx + halfWidth;
    const double minY = cy - halfHeight;
    const double maxY = cy + halfHeight;

    if (sourceX < minX || sourceX > maxX ||
        sourceY < minY || sourceY > maxY) {
        throw std::invalid_argument("Source lies outside the slowness grid.");
    }
}

EikonalStatus eikonalField(int nx, int ny, double dx, double cx, double cy,
                           const double* slowness, double sourceX, double sourceY,
                           double* travelTimes, EikonalOrder order) {
    const int nNodes = nx * ny;
    for (int node = 0; node < nNodes; ++node) {
        travelTimes[node] = kUnsetTravelTime;
    }

    IndexedMinHeap heap(static_cast<std::size_t>(nNodes));
    std::vector<NodeState> state(static_cast<std::size_t>(nNodes), NodeState::Unset);

    const double midX = static_cast<double>(nx - 1) / 2;
    const double midY = static_cast<double>(ny - 1) / 2;

    const int sourceGridX = std::floor((sourceX - cx) / dx + midX + 0.5e-3);
    const int sourceGridY = std::floor((sourceY - cy) / dx + midY + 0.5e-3);

    // If the source lies on a grid line, initialise nodes on both sides of it.
    int xOffsetMin = 0;
    if (((sourceX - cx) / dx + midX + 0.5e-3 - sourceGridX) < kSourceTolerance) {
        xOffsetMin = -1;
    }
    int yOffsetMin = 0;
    if (((sourceY - cy) / dx + midY + 0.5e-3 - sourceGridY) < kSourceTolerance) {
        yOffsetMin = -1;
    }

    for (int xOffset = xOffsetMin; xOffset < 2; ++xOffset) {
        const int gridX = sourceGridX + xOffset;
        for (int yOffset = yOffsetMin; yOffset < 2; ++yOffset) {
            const int gridY = sourceGridY + yOffset;
            if (gridX < 0 || gridX >= nx || gridY < 0 || gridY >= ny) {
                continue;
            }

            const double xPos = (gridX - midX) * dx + cx;
            const double yPos = (gridY - midY) * dx + cy;
            const int node = gridX + gridY * nx;
            const double localSlowness = slowness[node];
            const double travelTime =
                std::sqrt((xPos - sourceX) * (xPos - sourceX) +
                          (yPos - sourceY) * (yPos - sourceY)) *
                localSlowness;

            travelTimes[node] = travelTime;
            state[node] = NodeState::Source;
            heap.insertOrUpdate(node, travelTime);
        }
    }

    if (heap.empty()) {
        return EikonalStatus::NoSourceNodes;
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
            return EikonalStatus::IterationLimit;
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
                    order == EikonalOrder::Second &&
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
                    order == EikonalOrder::Second &&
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
                    order == EikonalOrder::Second &&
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
                    order == EikonalOrder::Second &&
                    state[node - 2 * nx] != NodeState::Source &&
                    state[node - nx] != NodeState::Source &&
                    travelTimes[node - 2 * nx] < travelTimes[node - nx]) {
                    useSecondY = true;
                    ySecond = -4. * travelTimes[node - nx] + travelTimes[node - 2 * nx];
                }
            }

            if (xUpwind == UpwindDirection::None && yUpwind == UpwindDirection::None) {
                return EikonalStatus::NoKnownNeighbours;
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
                            return EikonalStatus::QuadraticFailure;
                        }
                    } else {
                        newValue = (-b + std::sqrt(b * b - 4 * a * c)) / 2 / a;
                    }

                    if (quadraticIteration > 5) {
                        return EikonalStatus::QuadraticFailure;
                    }
                }
            }

            heap.insertOrUpdate(node, newValue);
            travelTimes[node] = newValue;
            state[node] = NodeState::Trial;
        }
    } while (true);

    return EikonalStatus::Success;
}
