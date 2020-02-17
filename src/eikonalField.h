#ifndef RAY_HEAD
#define RAY_HEAD

struct ray {
    int len;
    int memLen;
    double * x;
    double * y;
    ray();
    ~ray();
    void alloc();
    void alloc(int setMemLen);
};

void eikonalField(int nx, int ny, double dx, double cx, double cy,
                  double * s,
                  double sx, double sy,
                  double * tVals);

#endif
