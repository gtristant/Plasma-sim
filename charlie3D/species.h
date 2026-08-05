#ifndef SPECIES_H
#define SPECIES_H

#include <string>
#include <vector>

#include "field.h"

class World;

struct Particle {
    double3 pos;
    double3 vel;
    double mpw;

    Particle(double3 x, double3 v, double mpw) :
        pos{x}, vel{v}, mpw{mpw} {}
};

class Species {
    public:
        Species(const std::string &name, double mass, double charge, World &world);
        
        size_t getNumberOfParticles() const {return particles.size();}
        double getRealParticleCount() const {
            double count = 0.0;
            for(const Particle &p : particles) count += p.mpw;
            return count;
        }
        double3 getMomentum() const {
            double3 mom = {0.0, 0.0, 0.0};
            for(const Particle &p : particles) mom += p.vel * p.mpw;
            return mass * mom;
        }
        double getKE() const {
            double ke = 0.0;
            for(const Particle &p : particles) {
                ke += p.mpw * (p.vel(0)*p.vel(0) + p.vel(1)*p.vel(1) + p.vel(2)*p.vel(2));
            }
            return 0.5 * mass * ke;
        }

        void moveParticles();

        void computeNumberDensity();

        void addParticle(double3 pos, double3 vel, double mpw);

        void loadParticlesBox(double3 x1, double3 x2, double density, int num_mp);
        void loadParticlesBoxQS(double3 x1, double3 x2, double num_den, int3 num_mp);

        const std::string name;
        const double mass;
        const double charge;

        Field den;
        std::vector<Particle> particles;
    
    protected:
        World &world;
};

#endif