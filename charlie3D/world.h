#ifndef WORLD_H
#define WORLD_H

#include "field.h"
#include <vector>

class Species;

namespace Const {
    const double EPS0 = 8.854187817e-12; // Vacuum permittivity in F/m
    const double QE = 1.602176634e-19; // Elementary charge in C
    const double AMU = 1.66053906660e-27; // Atomic mass unit in kg
    const double ME = 9.10938356e-31;  // Electron mass in kg
    const double KB = 1.380649e-23; // Boltzmann constant in J/K
    const double PI = 3.14159265358979323846; // Pi
    const double EvToK = 11604.518121; // Conversion factor from eV to K
}

class World {
    public:
        World(int ni, int nj, int nk);

        void computeChargeDensity(std::vector<Species> &species);

        void setExtents(double x1, double y1, double z1, double x2, double y2, double z2);
        void setExtents(const double3 &x0, const double3 &x1);
        bool statisfiesDebyeLength(double lambda_D);

        double3 getX0() const {return double3(x0);}
        double3 getXm() const {return double3(xm);}
        double3 getXc() const {return double3(xc);}
        double3 getDh() const {return double3(dh);}

        double3 getLogicalCoordinate(double3 x) const;
        
        const int ni, nj, nk;
        int3 nn; // Number of grid points

        Field V;
        Field rho;
        Field3 ef;
        Field node_volumes;
    
    private:
        double3 x0; // Origin of the grid
        double3 xm; // Maximum coordinates
        double3 xc; // Center coordinates
        double3 dh; // Grid spacing

        void computeNodeVolumes();
};

#endif