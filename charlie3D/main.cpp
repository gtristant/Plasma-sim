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
    world.setExtents({-0.1, -0.1, 0.0}, {0.1, 0.1, 0.2});

    vector<Species> species;
    species.reserve(2);
    species.push_back(Species("O+", 16*AMU, QE, world));
    species.push_back(Species("e-", ME, -QE, world));

    int3 num_mp_ions = {41, 41, 41}, num_mp_elec = {21, 21, 21};

    species[0].loadParticlesBoxQS(world.getX0(), world.getXm(), 1e11, num_mp_ions);
    species[1].loadParticlesBoxQS(world.getX0(), world.getXc(), 1e11, num_mp_elec);

    for(Species &sp : species) sp.computeNumberDensity();

    world.computeChargeDensity(species);

    PotentialSolver solver(world, 5000, 0.01);
    std::cout << solver.solve() << std::endl;
    solver.computeEF();

    Output::fields(world, species);

    return 0;
}