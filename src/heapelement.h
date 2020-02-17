#ifndef HEAPELEMENT_H
#define HEAPELEMENT_H

//#include "main.h"
class heapElement
{
public:
    int nodeNum;
    double tVal;
    heapElement() {
        nodeNum = -1;
        tVal = 0;
    }
    bool operator<(heapElement op2) {
        return tVal < op2.tVal;
    }
    bool operator>(heapElement op2) {
        return tVal > op2.tVal;
    }
    heapElement operator=(heapElement op2) {
        nodeNum = op2.nodeNum;
        tVal = op2.tVal;
        return *this;
    }
};

#endif // HEAPELEMENT_H
