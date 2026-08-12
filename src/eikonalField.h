#ifndef EIKONAL_FIELD_H
#define EIKONAL_FIELD_H

enum class EikonalOrder {
    First = 1,
    Second = 2
};

void eikonalField(int nx, int ny, double dx, double cx, double cy,
                  const double* s,
                  double sx, double sy,
                  double* tVals,
                  EikonalOrder order = EikonalOrder::Second);

#endif // EIKONAL_FIELD_H
