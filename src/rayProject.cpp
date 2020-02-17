#include <iostream>
#include <cmath>

#include "rayProject.h"
//#include "queueFns.h"

//#include <fstream>
#include <omp.h>
#include "mex.h"
#include "matrix.h"
/*
 * eikonalField.cpp
 * Calculates multiple time fields for a given sound speed field.
 *
 * This is a MEX-file for MATLAB.
*/


using namespace std;

const double pi = 3.14159265358979323846;

/* The gateway function */
void mexFunction( int nlhs, mxArray *plhs[],
                  int nrhs, const mxArray *prhs[]) {
    //rhs should be: distField, dx, cx, cy,
//                        ds,
//                        sx, sy, rx, ry,
//                        projectMat
    if (nrhs != 10) {
        cout << "" << endl;
        mexErrMsgIdAndTxt("MyToolbox:arrayProduct:nrhs",
                          "Eight inputs required.");
    }

    //lhs should be:
    if (nlhs != 1) {
        cout << "" << endl;
        mexErrMsgIdAndTxt("MyToolbox:arrayProduct:nlhs",
                          "One output required.");
    }

    /* get the value of the scalar inputs  */
    double dx = mxGetScalar(prhs[1]);
    double cx = mxGetScalar(prhs[2]);
    double cy = mxGetScalar(prhs[3]);

    double ds = mxGetScalar(prhs[4]);

    double * sx = mxGetPr(prhs[5]);
    double * sy = mxGetPr(prhs[6]);

    double * rx = mxGetPr(prhs[7]);
    double * ry = mxGetPr(prhs[8]);

    double * distField = mxGetPr(prhs[0]);

    const size_t * dims = mxGetDimensions(prhs[0]);
    int nx = dims[0];
    int ny = dims[1];
    int nDistIlls;
    if (mxGetNumberOfDimensions(prhs[0]) < 3) {
        nDistIlls = 1;
    } else {
		nDistIlls = dims[2];
	}

    int nSrc = mxGetM(prhs[5])*mxGetN(prhs[5]);
    int nRec = mxGetM(prhs[7])*mxGetN(prhs[7]);

    if (nSrc > nDistIlls) {
        cout << nSrc << endl;
        cout << nDistIlls << endl;
        cout << "Number of sources greater than number of distortion fields" << endl;
        mexErrMsgIdAndTxt("Array Dimensions",
                          "Number of sources greater than number of distortion fields");
    }

    if (nSrc != mxGetN(prhs[9]) || nRec != mxGetM(prhs[9])) {
//        cout << nSrc << endl;
//        cout << mxGetN(prhs[9]) << endl;
        cout << "Number of sources and receivers don't match projection matrix" << endl;
        mexErrMsgIdAndTxt("Array Dimensions",
                          "Number of sources and receivers don't match projection matrix");
    }

    double * projMat = mxGetPr(prhs[9]);

        /* create the output matrix */
    plhs[0] = mxCreateDoubleMatrix(nx,ny,mxREAL);
    /* get a pointer to the real data in the output matrix */
    double * projField = mxGetPr(plhs[0]);




    #pragma omp parallel
    {
    #pragma omp for schedule(dynamic)
    for (int sCnt = 0; sCnt < nSrc; sCnt++) {
        for (int rCnt = 0; rCnt < nRec; rCnt++) {

            rayProjectRes(nx, ny, dx, cx, cy,
                        sx[sCnt], sy[sCnt],
                        rx[rCnt], ry[rCnt],
                        &(distField[nx*ny*sCnt]), ds,
                        projField, projMat[rCnt+sCnt*nRec]);
        }
    }
    }//end parallel
}


void rayProjectRes(int nx, int ny, double dx, double cx, double cy,
                double sx, double sy,
                double rx, double ry,
                double * tVals,  double ds,
                double * ttGrad, double residual) {
        // trace a ray and project the residual along its length. Don't store ray.
        // for speed we assume that it never leaves the tt mesh - don't do boundary checking

    if (sx == rx && sy == ry)
        return;

    double mx, my;
    mx = (nx-1)/2;
    my = (ny-1)/2;

    double px, py;
    px = rx;
    py = ry;

    double pgx, pgy;
    pgx = pgy = 0;

    int flag = 0;

    int rayCnt = 0;
    do {
        rayCnt++;

        double gx, gy;

        if (px == sx && py == sy || flag == 1) {
            //final position; current gradient is meaningless so use previous gradient
            gx = pgx;
            gy = pgy;
        } else {

            double gxa, gya;

            getGradient(gxa, gya, px, py,
                             tVals, nx, ny, dx, cx, cy,
                             mx, my);

//            // runge-kutta
//            double gxb, gyb;
//            double gxc, gyc;
//            double gxd, gyd;
//            getGradient(gxb, gyb, px - gxa*ds*0.5, py - gya*ds*0.5,
//                             tt, nx, ny, dx, cx, cy,
//                             mx, my);

//            getGradient(gxc, gyc, px - gxb*ds*0.5, py - gyb*ds*0.5,
//                             tt, nx, ny, dx, cx, cy,
//                             mx, my);

//            getGradient(gxd, gyd, px - gxc*ds, py - gyc*ds,
//                             tt, nx, ny, dx, cx, cy,
//                             mx, my);

//            gx = 0.1666666666666667*(gxa + 2*gxb + 2*gxc + gxd);
//            gy = 0.1666666666666667*(gya + 2*gyb + 2*gyc + gyd);

            gx = gxa;
            gy = gya;

            if (pgx == pgy && pgx == 0) {
                pgx = gx;
                pgy = gy;
            }
        }

//            if (flag == 1) {
//                cout << gx << "," << gy << endl;
//                cout << pgx << "," << pgy << endl;
//                cout << endl;
//            }

        //if (fabs(px)>100e-3 || fabs(py)>100e-3) break;

        //cout << rayCnt << ": " << px << "," << py << "\n";
        //cout << gx/gn << "," << gy/gn << "\n";

        // add residual to appropriate location

        int tileX = ceil(((px-cx)/dx+mx)-0.5);
        int tileY = ceil(((py-cy)/dx+my)-0.5);

        if (flag == 1) {
            cout << tileX << "," << tileY << endl;
        }

        int minTx = tileX-1;
        int maxTx = tileX+1;

        int minTy = tileY-1;
        int maxTy = tileY+1;

        for (int xCnt = minTx; xCnt <= maxTx; xCnt++) {
            double lx = (xCnt - mx)*dx+cx;
            for (int yCnt = minTy; yCnt <= maxTy; yCnt++) {
                double ly = (yCnt - my)*dx+cy;
                //a) check that pixel is intersected by ray section
                double start = (lx - px)*(-pgx) + (ly - py)*(-pgy);
                double end = (lx - (px))*(gx) + (ly - (py))*(gy) + ds;
                if (start > 0 && end > 0) {
                    double perpdist = abs((lx - px)*(-gy) + (ly - py)*(gx));
                    double lineInt;
                    if (perpdist >  dx*2)
                        lineInt = 0;
                    else {
                        lineInt = 0.5*(1+cos(perpdist/2/dx*pi))*dx;
                    }
                    ttGrad[xCnt+yCnt*nx] += lineInt*residual;
                }
            }
        }
        //ttGrad[tileX+tileY*nx] += ds*2*residual;

        //if close to source, stop
        if (px == sx && py == sy || flag == 1) {
            cout << sx << "," << sy << endl;
            cout << px << "," << py << endl;
            break;
        }

        px -= ds*gx;
        py -= ds*gy;

        pgx = gx;
        pgy = gy;


        //if fairly close to source, set next point to source
//            if (fabs(px - sx) < ds && fabs(py - sy) < ds) {
//                px = sx;//+ds*gx*0.0001;
//                py = sy;//+ds*gy*0.0001;
//                cout << "close"<< endl;
//                cout << sx << "," << sy << endl;
//                cout << px << "," << py << endl;
//                cout << endl;
//                flag = 1;
//            } else if (fabs(px - sx) < dx*2 && fabs(py - sy) < dx*2) {
        if (fabs(px - sx) < dx*2 && fabs(py - sy) < dx*2) {
            px = 0.5*(px+ds*gx + sx);
            py = 0.5*(py+ds*gy + sy);
            break;
        }


        if (rayCnt > 10000) {
                cout << "ray break!" << endl;
                break;
            }
    } while(1);
    return;
}

inline void getGradient(double & gx, double & gy, double px, double py,
                 double * tt, int nx, int ny, double dx, double cx, double cy,
                 double mx, double my) {
    double ex, ey;
    double w;
    double ua, ub;
    int lx, ly;
    gx = 0;
    for (int intpCnt = 0; intpCnt < 4; intpCnt++) {
            ex = (px-cx)/dx + mx-0.5;
            ey = (py-cy)/dx + my;
            switch (intpCnt) {
            case 0:
                    lx = floor(ex);
                    ly = floor(ey);
                    break;
            case 1:
                    lx = floor(ex) + 1;
                    ly = floor(ey);
                    break;
            case 2:
                    lx = floor(ex) + 1;
                    ly = floor(ey) + 1;
                    break;
            case 3:
                    lx = floor(ex);
                    ly = floor(ey) + 1;
                    break;
            }
            w = (1-abs(ex-lx))*(1-abs(ey-ly));
            ua = tt[lx+ly*nx];
            ub = tt[(lx+1)+ly*nx];
            gx += w*(ub - ua)/dx;
    }

    // calculate gradient y
    gy = 0;
    for (int intpCnt = 0; intpCnt < 4; intpCnt++) {
            ex = (px-cx)/dx + mx;
            ey = (py-cy)/dx + my-0.5;
            switch (intpCnt) {
            case 0:
                    lx = floor(ex);
                    ly = floor(ey);
                    break;
            case 1:
                    lx = floor(ex) + 1;
                    ly = floor(ey);
                    break;
            case 2:
                    lx = floor(ex) + 1;
                    ly = floor(ey) + 1;
                    break;
            case 3:
                    lx = floor(ex);
                    ly = floor(ey) + 1;
                    break;
            }
            w = (1-abs(ex-lx))*(1-abs(ey-ly));
            ua = tt[lx+ly*nx];
            ub = tt[lx+(ly+1)*nx];
            gy += w*(ub - ua)/dx;
    }

    // normalise gradient
    double gn = sqrt(gx*gx+gy*gy);
    if (gn > 0) {
        gx /= gn;
        gy /= gn;
    }
}
