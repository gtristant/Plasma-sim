#include "potential_solver.h"

#include <math.h>
#include <iostream>

bool PotentialSolver::solve() { //Assumes that border are respected
    Field &V = this->world.V;

    const double w = 1.4;
    
    double L2_norm = 0.0;

    double idx2 = 1. / (this->world.getDh()[0] * this->world.getDh()[0]);
    double idy2 = 1. / (this->world.getDh()[1] * this->world.getDh()[1]);
    double idz2 = 1. / (this->world.getDh()[2] * this->world.getDh()[2]);

    bool converged = false;

    for(unsigned int it = 0; it < this->max_solver_it; it++) {
        //for(int j = 1; j < this->world.nj - 1; j++) for(int k = 1; k < this->world.nk - 1; k++) V[0][j][k] = (4 * V(1, j, k) - V(2, j, k)) / 3;
        //for(int i = 1; i < this->world.ni - 1; i++) for(int k = 1; k < this->world.nk - 1; k++) V[i][0][k] = (4 * V(i, 1, k) - V(i, 2, k)) / 3;
        //for(int j = 1; j < this->world.nj - 1; j++) for(int i = 1; i < this->world.ni - 1; i++) V[i][j][0] = (4 * V(i, j, 1) - V(i, j, 2)) / 3;

        // Gauss Seidel
        for(int i = 1; i < this->world.ni - 1; i++) {
            for(int j = 1; j < this->world.nj - 1; j++) {
                for(int k = 1; k < this->world.nk - 1; k++) {
                    double V_star = (this->world.rho(i, j, k) / Const::EPS0 +
                        idx2 * (V(i-1, j, k) + V(i+1, j, k)) + 
                        idy2 * (V(i, j-1, k) + V(i, j+1, k)) + 
                        idz2 * (V(i, j, k-1) + V(i, j, k+1))
                    ) / (2 * idx2 + 2 * idy2 + 2 * idz2);

                    V[i][j][k] = (1 - w) * V(i, j, k) + w * V_star;
                }
            }
        }

        if(it % 50 == 0) {
            double norm = 0.0;
            for(int i = 1; i < this->world.ni - 1; i++) {
                for(int j = 1; j < this->world.nj - 1; j++) {
                    for(int k = 1; k < this->world.nk - 1; k++) {
                        double V_star = (this->world.rho(i, j, k) / Const::EPS0 +
                            idx2 * (V(i-1, j, k) + V(i+1, j, k)) + 
                            idy2 * (V(i, j-1, k) + V(i, j+1, k)) + 
                            idz2 * (V(i, j, k-1) + V(i, j, k+1))
                        ) / (2 * idx2 + 2 * idy2 + 2 * idz2);
                        double Rijk = V_star - V(i, j, k);

                        norm += Rijk * Rijk;
                    }
                }
            }
            L2_norm = sqrt(norm / (world.ni * world.nj * world.nk));
            if(L2_norm < tolerance) {converged = true; break;}
        }
    }

    if(!converged) std::cerr << "GS failed to converge : L2 = " << L2_norm << std::endl;
    return converged;
}

void PotentialSolver::computeEF() {
    Field &V = this->world.V;

    int ni = this->world.ni;
    int nj = this->world.nj;
    int nk = this->world.nk;

    double idx = 1. / (2. * this->world.getDh()[0]);
    double idy = 1. / (2. * this->world.getDh()[1]);
    double idz = 1. / (2. * this->world.getDh()[2]);

    for(int i = 0; i < ni; i++) {
        for(int j = 0; j < nj; j++) {
            for(int k = 0; k < nk; k++) {
                double3 &ef = this->world.ef[i][j][k];

                if(i == 0) ef[0] = (3 * V(0,j,k) - 4 * V(1,j,k) + V(2,j,k)) * idx;
                else if(i == ni - 1) ef[0] = (-3 * V(ni - 1,j,k) + 4 * V(ni - 2,j,k) - V(ni - 3,j,k)) * idx;
                else ef[0] = - (V(i+1,j,k) - V(i-1,j,k)) * idx;

                if(j == 0) ef[1] = (3 * V(i,0,k) - 4 * V(i,1,k) + V(i,2,k)) * idy;
                else if(j == nj - 1) ef[1] = (-3 * V(i,nj - 1,k) + 4 * V(i,nj - 2,k) - V(i,nj - 3,k)) * idy;
                else ef[1] = - (V(i,j+1,k) - V(i,j-1,k)) * idy;

                if(k == 0) ef[2] = (3 * V(i,j,0) - 4 * V(i,j,1) + V(i,j,2)) * idz;
                else if(k == nk - 1) ef[2] = (-3 * V(i,j,nk - 1) + 4 * V(i,j,nk - 2) - V(i,j,nk - 3)) * idz;
                else ef[2] = - (V(i,j,k+1) - V(i,j,k-1)) * idz;
            }
        }
    }
}