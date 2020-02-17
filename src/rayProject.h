#ifndef RAYPROJECT_HEAD
#define RAYPROJECT_HEAD

void rayProjectRes(int nx, int ny, double dx, double cx, double cy,
                double sx, double sy,
                double rx, double ry,
                double * tVals,  double ds,
                double * ttGrad, double residual);
inline void getGradient(double & gx, double & gy, double px, double py,
                 double * tt, int nx, int ny, double dx, double cx, double cy,
                 double mx, double my);

#endif
