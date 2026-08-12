#include "eikonalField.h"
#include "mex.h"
#include "matrix.h"

/* The gateway function */
void mexFunction( int nlhs, mxArray *plhs[],
                  int nrhs, const mxArray *prhs[]) {
    // rhs: slowness, s0, dx, cx, cy, sx, sy [, order]
    // sx and sy are vectors. order is optional: 1 = first order, 2 = second order.
    if (nrhs != 7 && nrhs != 8) {
        mexErrMsgIdAndTxt("eikonalField:nrhs",
                          "Seven or eight inputs required.");
    }

    //lhs should be:
    if (nlhs != 1) {
        mexErrMsgIdAndTxt("MyToolbox:arrayProduct:nlhs",
                          "One output required.");
    }

    /* get the value of the scalar input  */
    double s0 = mxGetScalar(prhs[1]);
    double dx = mxGetScalar(prhs[2]);
    double cx = mxGetScalar(prhs[3]);
    double cy = mxGetScalar(prhs[4]);

    double * sx = mxGetPr(prhs[5]);
    double * sy = mxGetPr(prhs[6]);

    double * s = mxGetPr(prhs[0]);

    EikonalOrder order = EikonalOrder::Second;
    if (nrhs == 8) {
        if (!mxIsDouble(prhs[7]) || mxIsComplex(prhs[7]) ||
                mxGetNumberOfElements(prhs[7]) != 1) {
            mexErrMsgIdAndTxt("eikonalField:order",
                              "Order must be a real scalar with value 1 or 2.");
        }
        const double orderValue = mxGetScalar(prhs[7]);
        if (orderValue == 1.0) {
            order = EikonalOrder::First;
        } else if (orderValue == 2.0) {
            order = EikonalOrder::Second;
        } else {
            mexErrMsgIdAndTxt("eikonalField:order",
                              "Order must be 1 or 2.");
        }
    }

    int nx = mxGetM(prhs[0]);
    int ny = mxGetN(prhs[0]);

    int nTr = mxGetM(prhs[5])*mxGetN(prhs[5]);


        /* create the output matrix */
    size_t dims[3];
    dims[0] = nx;
    dims[1] = ny;
    dims[2] = nTr;
    plhs[0] = mxCreateNumericArray(3, dims,
         mxDOUBLE_CLASS, mxREAL);

    //plhs[0] = mxCreateDoubleMatrix(nx,ny,mxREAL);
    /* get a pointer to the real data in the output matrix */

    double * allFields = mxGetPr(plhs[0]);

    int iserror = 0;

//    #pragma omp parallel
//    {
//    #pragma omp for schedule(dynamic)
    #pragma omp parallel for ordered schedule(dynamic)
    for (int cnt = 0; cnt < nTr; cnt++) {
        double * outMatrix = &(allFields[nx*ny*cnt]);
//        for (int bcnt = 0; bcnt < nx*ny; bcnt++)
//            outMatrix[bcnt] = 0;
        eikonalField(nx,ny,dx,cx,cy,s,sx[cnt],sy[cnt],outMatrix,order);
        if (outMatrix[0] == -1) {
            iserror = 1;
        }
        if (outMatrix[0] == -2) {
            iserror = 2;
        }
    }
    //}//end parallel
    if (iserror == 1)
        mexErrMsgTxt("Error in eikonal solver. Most likely is that you put in a silly slowness map.");
    if (iserror == 2)
        mexErrMsgTxt("Error in eikonal solver. Most likely is that you put in a silly slowness map. 2");
}
