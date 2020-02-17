#ifndef BINHEAP_H
#define BINHEAP_H

#include <vector>
#include <iostream>
#include <cmath>

#include "heapelement.h"
//#include "main.h"

using namespace std;

class binheap {
    void bubbleUp(int currEl) {
        int parEl = (currEl-1)/2; //parent
        while (currEl > 0 && data[currEl] < data[parEl]) {
            //swap the elements
            heapElement m = data[parEl];
            data[parEl] = data[currEl];
            data[currEl] = m;
            //update the references
            nodeHeapRefs[data[currEl].nodeNum] = currEl;
            nodeHeapRefs[data[parEl].nodeNum] = parEl;
            //change the current element to its parent
            currEl = parEl;
            parEl = (currEl-1)/2;
        }
    }

public:
    vector<int> nodeHeapRefs; //this is needed so we can go from a node to a location in the heap
    vector<heapElement> data;

    int size() {
        return data.size();
    }

    void setNodes(int nNodes) {
        nodeHeapRefs.assign(nNodes,-1);
    }


    binheap() {
    }

    void insert(heapElement newData) {
        data.push_back(newData);
        int currEl = data.size() - 1;
        nodeHeapRefs[newData.nodeNum] = currEl;
        bubbleUp(currEl);
    }

    void clear() {
        nodeHeapRefs.assign(nodeHeapRefs.size(),-1);
        data.clear();
    }

    void updateTimeFromNode(int node, double newTime) {
        int currEl = nodeHeapRefs[node];
        if (currEl >= 0)
            updateTime(currEl, newTime);
        else {
            //doesn't already exist - have to add it
            heapElement newData;
            newData.nodeNum = node;
            newData.tVal = newTime;
            insert(newData);
        }
    }
    void updateTime(int currEl, double newTime) {
        //assume that newTime must be less than before otherwise it wouldn't be updated
        data[currEl].tVal = newTime;
        bubbleUp(currEl);
    }

    heapElement deleteroot() {
        //store the root
        heapElement root = data[0];
        nodeHeapRefs[root.nodeNum] = -1;
        //copy last element to root location
        data[0] = data.back();
        nodeHeapRefs[data[0].nodeNum] = 0;
        //delete last element
        data.pop_back();
        int nels = data.size();

        //now propagate first element through
        int currEl = 0;
        int childEl1 = currEl*2+1;
        int childEl2 = currEl*2+2;
        while ( (childEl1 < nels && data[childEl1] < data[currEl])
               || (childEl2 < nels && data[childEl2] < data[currEl]) ) {
            int useChild = childEl2;
            if (data[childEl1] < data[childEl2]) {
                useChild = childEl1;
            }
            //swap
            heapElement m = data[useChild];
            data[useChild] = data[currEl];
            data[currEl] = m;
            //update references
            nodeHeapRefs[data[useChild].nodeNum] = useChild;
            nodeHeapRefs[data[currEl].nodeNum] = currEl;

            //update to next current element
            currEl = useChild;
            childEl1 = currEl*2+1;
            childEl2 = currEl*2+2;
        }

        return root;
    }

    int nrows() {
        int l = data.size();
        int n = 0;
        while (l > 0) {
            cout << (1 << (n)) << endl;
            l -= (1 << (n++));
        }
        cout << endl;
        return n;
    }
};


#endif // BINHEAP_H
