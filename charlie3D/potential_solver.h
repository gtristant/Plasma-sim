#ifndef POTENTIAL_SOLVER_H
#define POTENTIAL_SOLVER_H

#include "world.h"

class PotentialSolver {
    public:
        PotentialSolver(World &world, int max_it, double tol);

        bool solve();
        void computeEF();

    private:
        World &world;
        unsigned int max_solver_it;
        double tolerance;
};

#endif