#include "potential_solver.h"

#include <math.h>
#include <iostream>

PotentialSolver::PotentialSolver(World &world, int max_it, double tol) :
    world(world), max_solver_it(max_it), tolerance(tol) {}

bool PotentialSolver::solve() { //Assumes that border are respected
    Field &rho = this->world.rho;
    Field &V = this->world.V;

    const double w = 1.4;
    
    double L2_norm = 0.0;

    double idx2 = 1. / (this->world.getDh()[0] * this->world.getDh()[0]);
    double idy2 = 1. / (this->world.getDh()[1] * this->world.getDh()[1]);
    double idz2 = 1. / (this->world.getDh()[2] * this->world.getDh()[2]);

    bool converged = false;

    for(unsigned int it = 0; it < this->max_solver_it; it++) {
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
    Field3 &ef = this->world.ef;
    Field &V = this->world.V;

    int ni = this->world.ni;
    int nj = this->world.nj;
    int nk = this->world.nk;

    double idx2 = 1. / (this->world.getDh()[0] * this->world.getDh()[0]);
    double idy2 = 1. / (this->world.getDh()[1] * this->world.getDh()[1]);
    double idz2 = 1. / (this->world.getDh()[2] * this->world.getDh()[2]);

    for(int i = 0; i < ni; i++) {
        for(int j = 0; j < nj; j++) {
            for(int k = 0; k < nk; k++) {
                double3 &ef = this->world.ef[i][j][k];

                if(i == 0) ef[0] = (3 * V(0,j,k) + 4 * V(1,j,k) - V(2,j,k)) * idx2;
                else if(i == ni - 1) ef[0] = (-V(ni - 3,j,k) + 4 * V(ni - 2,j,k) - V(ni - 1,j,k)) * idx2;
                else ef[0] = - (V(i+1,j,k) - V(i-1,j,k)) * idx2;

                if(j == 0) ef[1] = (3 * V(i,0,k) + 4 * V(i,1,k) - V(i,2,k)) * idy2;
                else if(j == nj - 1) ef[1] = (-V(i,nj - 3,k) + 4 * V(i,nj - 2,k) - V(i,nj - 1,k)) * idy2;
                else ef[1] = - (V(i,j+1,k) - V(i,j-1,k)) * idy2;

                if(k == 0) ef[2] = (3 * V(i,j,0) + 4 * V(i,j,1) - V(i,j,2)) * idz2;
                else if(k == nk - 1) ef[2] = (-V(i,j,nk - 3) + 4 * V(i,j,nk - 2) - V(i,j,nk - 1)) * idz2;
                else ef[2] = - (V(i,j,k+1) - V(i,j,k-1)) * idz2;
            }
        }
    }
}