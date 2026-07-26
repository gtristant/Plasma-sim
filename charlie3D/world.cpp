#include "world.h"

#include <cmath>

using namespace std;
using namespace Const;

World::World(int ni, int nj, int nk) :
    ni(ni), nj(nj), nk(nk), nn{ni, nj, nk},
    V(ni, nj, nk), rho(ni, nj, nk), ef(ni, nj, nk),
    node_volumes(ni, nj, nk) {}

void World::setExtents(double x1, double y1, double z1, double x2, double y2, double z2) {
    this->x0[0] = x1; this->x0[1] = y1; this->x0[2] = z1;
    this->xm[0] = x2; this->xm[1] = y2; this->xm[2] = z2;

    for (int i = 0; i < 3; ++i) {
        dh[i] = (xm[i] - x0[i]) / (nn[i] - 1);
        xc[i] = 0.5 * (x0[i] + xm[i]);
    }
}
void World::setExtents(const double3 &_x0, const double3 &_x1) {
    this->x0 = _x0;
    this->xm = _x1;

    for (int i = 0; i < 3; ++i) {
        dh[i] = (xm[i] - this->x0[i]) / (nn[i] - 1);
        xc[i] = 0.5 * (this->x0[i] + xm[i]);
    }
}

bool World::statisfiesDebyeLength(double lambda_D) {
    double dV = dh[0] * dh[1] * dh[2];
    double debyeVolume = (4.0 / 3.0) * M_PI * std::pow(lambda_D, 3);
    return dV < debyeVolume;
}