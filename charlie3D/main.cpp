#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>

#include "field.h"
#include "world.h"
#include "output.h"
#include "potential_solver.h"

int main() {
    World world(21, 21, 21);
    world.setExtents({-0.1, -0.1, 0.0}, {0.1, 0.1, 0.2});

    for(int j = 0; j < world.nj; j++) for(int k = 0; k < world.nk; k++) {
        world.V[0][j][k] = 1;
        world.V[world.ni-1][j][k] = -1;
    }

    PotentialSolver solver(world, 5000, 0.01);
    std::cout << solver.solve() << std::endl;
    solver.computeEF();

    Output::fields(world);
    return 0;
}