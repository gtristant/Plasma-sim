#include "world.h"

#include "species.h"

#include <cmath>

using namespace std;
using namespace Const;

World::World(int ni, int nj, int nk) :
    ni(ni), nj(nj), nk(nk), nn{ni, nj, nk},
    V(ni, nj, nk), rho(ni, nj, nk), ef(ni, nj, nk),
    node_volumes(ni, nj, nk) {
        start_time = std::chrono::high_resolution_clock::now();
    }

bool World::inBounds(double3 x) const {
    for(int i = 0; i < 3; i++) {
        if(x[i] < x0[i] || x[i] > xm[i]) return false;
    }
    return true;
}

void World::computeChargeDensity(std::vector<Species> &species) {
    rho = 0;
    for(Species &sp : species) {
        if(sp.charge == 0) continue;
        rho += sp.charge * sp.den;
    }
}

void World::setExtents(double x1, double y1, double z1, double x2, double y2, double z2) {
    this->setExtents({x1, y1, z1}, {x2, y2, z2});
}
void World::setExtents(const double3 &_x0, const double3 &_x1) {
    this->x0 = _x0;
    this->xm = _x1;

    for (int i = 0; i < 3; ++i) {
        dh[i] = (xm[i] - this->x0[i]) / (nn[i] - 1);
        xc[i] = 0.5 * (this->x0[i] + xm[i]);
    }

    computeNodeVolumes();
}

bool World::statisfiesDebyeLength(double lambda_D) {
    double dV = dh[0] * dh[1] * dh[2];
    double debyeVolume = (4.0 / 3.0) * M_PI * std::pow(lambda_D, 3);
    return dV < debyeVolume;
}

double3 World::getLogicalCoordinate(double3 x) const {
    double3 lc;
    lc[0] = (x(0) - x0(0)) / dh(0);
    lc[1] = (x(1) - x0(1)) / dh(1);
    lc[2] = (x(2) - x0(2)) / dh(2);
    return lc;
}

void World::computeNodeVolumes() {
    for(int i = 0; i < ni; i++) {
        for(int j = 0; j < nj; j++) {
            for(int k = 0; k < nk; k++) {
                double vol = dh[0] * dh[1] * dh[2];
                if(i == 0 || i == ni-1) vol *= 0.5;
                if(j == 0 || j == nj-1) vol *= 0.5;
                if(k == 0 || k == nk-1) vol *= 0.5;
                node_volumes[i][j][k] = vol;
            }
        }
    }
}