#ifndef EIKONAL_FIELD_H
#define EIKONAL_FIELD_H

enum class EikonalOrder {
    First = 1,
    Second = 2
};

enum class EikonalStatus {
    Success = 0,
    NoSourceNodes,
    NoKnownNeighbours,
    IterationLimit,
    QuadraticFailure
};

// Validate physical/numerical grid inputs shared by all language interfaces.
// Throws std::invalid_argument if an input is invalid.
void validateEikonalGrid(int nx, int ny, double dx, double cx, double cy,
                         const double* slowness);

// Validate a source position against the node-centred grid extent.
// Throws std::invalid_argument if the source is invalid or outside the grid.
void validateEikonalSource(int nx, int ny, double dx, double cx, double cy,
                           double sourceX, double sourceY);

EikonalStatus eikonalField(int nx, int ny, double dx, double cx, double cy,
                           const double* slowness,
                           double sourceX, double sourceY,
                           double* travelTimes,
                           EikonalOrder order = EikonalOrder::Second);

#endif // EIKONAL_FIELD_H
