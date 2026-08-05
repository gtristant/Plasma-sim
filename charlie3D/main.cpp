#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>

#include "field.h"
#include "world.h"
#include "output.h"
#include "species.h"
#include "potential_solver.h"

#include <time.h>
#include <stdlib.h>

using namespace std;
using namespace Const;

int main() {
    srand(time(NULL));
    World world(21, 21, 21);
    world.setExtents({-0.1, -0.1, -0.1}, {0.1, 0.1, 0.1});
    world.setTime(2e-10, 10000);
    world.V = 0.0;
    world.ef = 0.0;

    vector<Species> species;
    species.push_back(Species("O+", 16*AMU, QE, world));
    species.push_back(Species("e-", ME, -QE, world));

    int3 num_mp_ions = {41, 41, 41}, num_mp_elec = {21, 21, 21};

    //species[0].loadParticlesBoxQS(world.getX0(), world.getXm(), 1e11, num_mp_ions);
    species[0].den = 1e11;
    species[1].loadParticlesBoxQS(world.getX0(), world.getXc(), 1e11, num_mp_elec);

    PotentialSolver solver(world, 5000, 1e-5);
    solver.solve();
    solver.computeEF();
    
    while(world.advanceTime()) {
        //for(Species &sp : species) {
            species[1].moveParticles();
            species[1].computeNumberDensity();
        //}

        world.computeChargeDensity(species);

        solver.solve();
        solver.computeEF();

        Output::diagOutput(world, species);

        if(world.getTs() % 100 == 0 || world.isLastTimeStep()) {
            Output::fields(world, species);
            Output::screenOutput(world, species);
        }
    }

    cout << "Simulation took " << world.getWallTime() << " seconds." << endl;

    return 0;
}