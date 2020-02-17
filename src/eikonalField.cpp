#include <iostream>
#include <cmath>

#include "eikonalField.h"
#include "binheap.h"
#include "heapelement.h"
//#include "queueFns.h"

//#include <fstream>
#include <omp.h>

//5th Feb 2014
//updated to binheap
//attempts made to improve accuracy


using namespace std;

const double pi = 3.14159265358979323846;




void eikonalField(int nx, int ny, double dx, double cx, double cy,  double * s, double sx, double sy, double * tVals) {


//    cout << nx << endl;
//    cout << ny << endl;
//    cout << dx << endl;
//    cout << cx << endl;
//    cout << cy << endl;

	//create tt grid
        //double * tt = new double[nx*ny];
//	for (int cnt = 0; cnt < nx*ny; cnt++) {
//		tt[cnt] = -1.;
//	}

    int nNodes = nx*ny;

//    vector<double>tVals(nNodes);
//    tVals.assign(nNodes,1e40);
    for (int cnt = 0; cnt < nNodes; cnt++)
        tVals[cnt] = 1e40;



//	int * state = new int[nx*ny];
//	for (int cnt = 0; cnt < nx*ny; cnt++) {
//		state[cnt] = 0;
//	}

    binheap bh;
    bh.setNodes(nx*ny); //x fast, y slow


    vector<int>state(nNodes);
    state.assign(nNodes,0);
/*
State values:
0 - unset
1 - in 'test' zone
10 - solved
20 - source
*/

    double mx = double(nx-1)/2;
    double my = double(ny-1)/2;

    int xSetB = floor((sx-cx)/dx+mx+0.5e-3);
    int ySetB = floor((sy-cy)/dx+my+0.5e-3);
    //double sS = s[xSetB+ySetB*nx];

    //could increase the range if necessary
    int xMin = 0;
    if (((sx-cx)/dx+mx+0.5e-3 - xSetB) < 1e-3) {
        xMin = -1;
    }
    int yMin = 0;
    if (((sy-cy)/dx+my+0.5e-3 - ySetB) < 1e-3) {
        yMin = -1;
    }
//    cout << xSetB << endl;
//    cout << ySetB << endl;
//    cout << endl;
//    cout << xMin << endl;
//    cout << yMin << endl;
//    return;
    for (int xCnt = xMin; xCnt < 2; xCnt++) {
        int xSet = xSetB + xCnt;
        for (int yCnt = yMin; yCnt < 2; yCnt++) {
            int ySet = ySetB + yCnt;
            if (xSet < 0 || xSet >= nx || ySet < 0 || ySet >= ny)
                continue;

//	for (int cnt = 0; cnt < 4; cnt++) {
//        // initialise

//        if (cnt == 0) {

//        } else if (cnt == 1) {
//                xSet = floor((sx-cx)/dx+mx);
//                ySet = floor((sy-cy)/dx+my)+1;
//        } else if (cnt == 2) {
//                xSet = floor((sx-cx)/dx+mx)+1;
//                ySet = floor((sy-cy)/dx+my)+1;
//        } else {
//                xSet = floor((sx-cx)/dx+mx)+1;
//                ySet = floor((sy-cy)/dx+my);
//        }


            double xPos = (xSet-mx)*dx + cx;
            double yPos = (ySet-my)*dx + cy;
            double sL = s[xSet+ySet*nx];
    //        if (sL != sS) {
    //            continue;
    //        }
            double time = sqrt((xPos-sx)*(xPos-sx) + (yPos-sy)*(yPos-sy))* sL;

            int nSet = xSet+ySet*nx;

            heapElement newHeapEl;

            newHeapEl.nodeNum = nSet;
            newHeapEl.tVal = time;

            tVals[nSet] = time;
            state[nSet] = 20;
//            cout << xPos - sx << endl;
//            cout << xSet <<"," << ySet << ": " << time << endl;

            bh.insert(newHeapEl);
        }
	}
//    return;

    if (bh.size() == 0) {
		cout << "No source points set. Probably due to grid being too small. Try increasing nx, ny or dx.\n";
                return;
	}


    int itCnt = 0;
	do {
		itCnt++;

        if (bh.size() == 0) break;
        heapElement minTime = bh.deleteroot();

        int xTrial = minTime.nodeNum % nx;
        int yTrial = minTime.nodeNum / nx;
        state[xTrial+yTrial*nx] = 10;
//        if (itCnt > 630 && itCnt < 645) {
//            cout << itCnt << ":" << xTrial << "," << yTrial << ": " << minTime.tVal << endl;
//            cout << bh.size() << endl;
//            //cout << tVals[minTime.nodeNum] << endl;
//        }

        //cout << "Iteration: " << itCnt << "\n";
        //safety
        if (itCnt > nx*ny*10) { //prevents any bugs causing infinitite loops
            cout << "Error. Something has gone wrong. Too many iterations required to solve." << endl;
            break;
        }

        for (int updateCnt = 0; updateCnt < 4; updateCnt++) {
            int upx, upy;
            upx = xTrial;
            upy = yTrial;

			switch (updateCnt) {
			case 0:
                upx++;
				break;
			case 1:
                upy++;
				break;
			case 2:
                upx--;
				break;
			case 3:
                upy--;
				break;
//            case 4:
//                upx+=2;
//				break;
//            case 5:
//                upy+=2;
//				break;
//            case 6:
//                upx-=2;
//				break;
//            case 7:
//                upy-=2;
//				break;
//            case 8:
//                upx++;
//                upy++;
//                break;
//            case 9:
//                upx--;
//                upy++;
//                break;
//            case 10:
//                upx--;
//                upy--;
//                break;
//            case 11:
//                upx++;
//                upy--;
//                break;
			default:
				break;
			}

//            if (itCnt == 637)
//                cout << "Testing: " << upx << "," << upy << endl;


            if (upx >= nx || upy >= ny  || upx < 0 || upy < 0 ) {
				continue;
			}
            int p = upx+upy*nx;
            if (tVals[p] < minTime.tVal || state[p] == 20
                    || state[p] == 10 //recent addition
                    ) {
                continue;
            }
//            if (itCnt == 637)
//                cout << "Good to update." << endl;
            //so this is a valid location to update


            double ux, uy;
            double uxs, uys; //2nd order ux, uy
			int sx, sy;	//contain switch fns (popovici 2002)

            uxs = uys = ux = uy = sx = sy = 0;

			int fx, fy; //determine upwind side
			fx = 0;
			fy = 0;



            //decide (based on 1st order) which is upwind side: 1 - positive, 2 - negative, 0 - neither
            if (upx+1 < nx && state[p+1] != 0)
				fx = 1;

            if (upx-1 >= 0 && state[p-1] != 0) {
				if (fx == 1) {
                    if (tVals[p-1] <= tVals[p+1]) fx = 2;
				} else {
					fx = 2;
				}
			}

            if (upy+1 < ny && state[p+nx] != 0)
				fy = 1;

            if (upy-1 >= 0 && state[p-nx] != 0) {
				if (fy == 1) {
                    if (tVals[p-nx] <= tVals[p+nx]) fy = 2;
				} else {
					fy = 2;
				}
			}


            //check whether to do 2nd order or not
			if (fx == 1) {
                ux = -2.*tVals[p+1];
                if (upx+2 < nx && state[p+2] != 0 && 1 == 1
                        && state[p+2] != 20
                        && state[p+1] != 20
                    && tVals[p+2] < tVals[p+1]) {
					sx = 1;
                    uxs = -4.*tVals[p+1]+tVals[p+2];
				} else {
					sx = 0;
				}
			}


			if (fx == 2) {
                ux = -2.*tVals[p-1];
                if (upx-2 >= 0  && state[p-2] != 0 && 1 == 1
                        && state[p-2] != 20
                        && state[p-1] != 20
                         && tVals[p-2] < tVals[p-1]) {
					sx = 1;
                    uxs = -4.*tVals[p-1]+tVals[p-2];
				} else {
					sx = 0;
				}
			}

			if (fy == 1) {
                uy =  -2.*tVals[p+nx];
                if (upy+2 < ny && state[p+2*nx] != 0 && 1 == 1
                        && state[p+2*nx] != 20
                        && state[p+1*nx] != 20
                        && tVals[p+2*nx] < tVals[p+nx]) {
					sy = 1;
                    uys =  -4.*tVals[p+nx]+tVals[p+2*nx];
				} else {
					sy = 0;
				}
			}

			if (fy == 2) {
                uy = -2.*tVals[p-nx];
                if (upy-2 >= 0  && state[p-2*nx] != 0 && 1 == 1
                        && state[p-2*nx] != 20
                        && state[p-nx] != 20
                        && tVals[p-2*nx] < tVals[p-nx]) {
					sy = 1;
                    uys = -4.*tVals[p-nx]+tVals[p-2*nx];
				} else {
					sy = 0;
				}
			}


			if (fx == 0 && fy == 0) {
				cout << "Major error. All surrounding points unset." << "\n";
				cout << ux << "," << uy << endl;
				cout << sx << "," << sy << endl;
                return;
			}


            double newVal = 0.;


//            sx = 0;
//            sy = 0;

            double uxu = ux;
            double uyu = uy;
            if (sx == 1) uxu = uxs;
            if (sy == 1) uyu = uys;

            double sFact = 2*dx*s[p];//should change this
			if (fy == 0) {
                newVal = (sFact - uxu)/(2.+(double)sx);
			} else if (fx == 0) {
                newVal = (sFact - uyu)/(2.+(double)sy);
			} else {
                int itCnt = 0;
                while (newVal == 0.) { //loop so we can revert back to 1st order if necessary
                    itCnt++;

                    double sxTerm, syTerm;
                    sxTerm = (2.+(double)sx);
                    syTerm = (2.+(double)sy);

                    //Both are set, so it's quadratic time...
                    double a = sxTerm*sxTerm + syTerm*syTerm;
                    double b = 2*(sxTerm*uxu + syTerm*uyu);
                    double c = uxu*uxu+uyu*uyu-sFact*sFact;
                    if (b*b < 4*a*c) {
                        if (sx) {
                            uxu = ux;
                            sx = 0;
                        } else if (sy) {
                            uyu = uy;
                            sy = 0;
                        } else if (fabs(uxu - uyu) > sFact) {
                            //this is because the difference between the two is too big
                            //just use the largest and do it in one direction
                            if (uxu > uyu) {
                                newVal = (sFact - uxu)/sxTerm;
                            } else {
                                newVal = (sFact - uyu)/syTerm;
                            }
                            break;
                        } else {

                            //                        cout << "ERROR in quadratic term - becomes complex" << endl;
                            //						cout << ux << "," << uy << endl;
                            //						cout << ux - uy << endl;
                            //						cout << sFact << endl;
                            //						cout << sx << "," << sy << endl;
                            //                        cout << "s loc: " << s << endl;
                            //                        cout << s[0] << endl;

                            //cout << sx << "," << sy << endl;
                            tVals[0] = -1;
                            return;
                        }
                    } else {
                        newVal = (-b+sqrt(b*b-4*a*c))/2/a;
                        //break;
                    }
                    if (itCnt > 5) {
                        tVals[0] = -2;
                        return;
                    }
                }

			}

			//then we need to do updating
            if (state[p] == 0) {
                //we have to create a new item to go into the heap
                heapElement addEl;
                addEl.nodeNum = p;
                addEl.tVal = newVal;
                bh.insert(addEl);
            } else {
                bh.updateTimeFromNode(p,newVal);
            }

            tVals[p] = newVal;
            state[p] = 1;
            //return;


		}

	} while(1);

    //delete [] state;
    //delete [] qPos;

    return;
}
