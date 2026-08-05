#ifndef WORLD_H
#define WORLD_H

#include "field.h"
#include <vector>
#include <chrono>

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

        bool inBounds(double3 x) const;
        void setExtents(double x1, double y1, double z1, double x2, double y2, double z2);
        void setExtents(const double3 &x0, const double3 &x1);
        bool statisfiesDebyeLength(double lambda_D);

        double3 getX0() const {return double3(x0);}
        double3 getXm() const {return double3(xm);}
        double3 getXc() const {return double3(xc);}
        double3 getDh() const {return double3(dh);}

        int getTs() const {return ts;}
        double getTime() const {return dt * ts;}
        double getDt() const {return dt;}
        bool isLastTimeStep() const {return ts == max_ts - 1;}

        double getWallTime() const {
            auto end_time = std::chrono::high_resolution_clock::now();
            std::chrono::duration<double> elapsed = end_time - start_time;
            return elapsed.count();
        }

        void setTime(double dt, int max_ts) {ts = 0; this->dt = dt; this->max_ts = max_ts;}

        bool advanceTime() {ts++; return ts <= max_ts;}

        double3 getLogicalCoordinate(double3 x) const;

        double getPE() const {
            double pe = 0.0;
            for(int i=0; i<ni; i++)
                for(int j=0; j<nj; j++)
                    for(int k=0; k<nk; k++) {
                        double ef2 = ef(i,j,k)(0)*ef(i,j,k)(0) + ef(i,j,k)(1)*ef(i,j,k)(1) + ef(i,j,k)(2)*ef(i,j,k)(2);
                        pe += ef2 * node_volumes(i,j,k);
                    }
            return 0.5 * Const::EPS0 * pe;
        }
        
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

        double dt; // Time step size
        int ts, max_ts; // Timestep

        std::chrono::time_point<std::chrono::high_resolution_clock> start_time;

        void computeNodeVolumes();
};

#endif