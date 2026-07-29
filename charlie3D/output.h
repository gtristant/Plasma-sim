#ifndef OUTPUT_H
#define OUTPUT_H

#include "world.h"
#include "species.h"
#include <vector>
#include <fstream>

namespace Output {
    void fields(World &world, std::vector<Species> &species);
}

#endif