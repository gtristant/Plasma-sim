#include "species.h"

#include "world.h"

#include <stdlib.h>

Species::Species(const std::string &name, double mass, double charge, World &world) :
    name(name), mass(mass), charge(charge),
    den(world.ni, world.nj, world.nk), world(world) {}

void Species::moveParticles() {
    double dt = world.getDt();

    double3 x0 = world.getX0();
    double3 xm = world.getXm();

    for(Particle &part : particles) {
        double3 lc = world.getLogicalCoordinate(part.pos);
        double3 ef = world.ef.gather(lc);

        part.vel += (charge/mass) * ef * dt;
        part.pos += part.vel * dt;

        for(int i=0;i<3;i++) {
            if(part.pos[i] < x0[i]) {
                part.pos[i] = 2 * x0[i] - part.pos[i];
                part.vel[i] *= -1.0;
            }
            if(part.pos[i] > xm[i]) {
                part.pos[i] = 2 * xm[i] - part.pos[i];
                part.vel[i] *= -1.0;
            }
        }
    }
}

void Species::computeNumberDensity() {
    den = 0;
    for(Particle &part : particles) {
        double3 lc = world.getLogicalCoordinate(part.pos);
        den.scatter(lc, part.mpw);
    }

    den /= world.node_volumes;
}

void Species::addParticle(double3 pos, double3 vel, double mpw) {
    if(!world.inBounds(pos)) return;

    double3 lc = world.getLogicalCoordinate(pos);
    double3 ef = world.ef.gather(lc);

    vel -= 0.5 * (charge/mass) * ef * world.getDt();

    particles.emplace_back(pos, vel, mpw);
}

void Species::loadParticlesBox(double3 x1, double3 x2, double density, int num_mp) {
    double box_vol = (x2[0]-x1[0])*(x2[1]-x1[1])*(x2[2]-x1[2]);
    double num_par = box_vol * density;
    double mpw = num_par / num_mp;

    particles.reserve(num_mp);

    for(int p = 0; p < num_mp; p++) {
        double3 pos;

        pos[0] = x1[0] + (x2[0] - x1[0]) * rand() / (double) RAND_MAX;
        pos[1] = x1[1] + (x2[1] - x1[1]) * rand() / (double) RAND_MAX;
        pos[2] = x1[2] + (x2[2] - x1[2]) * rand() / (double) RAND_MAX;

        double3 vel {0, 0, 0};
        addParticle(pos, vel, mpw);
    }
}

void Species::loadParticlesBoxQS(double3 x1,double3 x2,double num_den,int3 num_sim){
    double box_vol = (x2[0]-x1[0]) * (x2[1]-x1[1]) * (x2[2]-x1[2]);
    int num_sim_tot = (num_sim[0]-1) * (num_sim[1]-1) * (num_sim[2]-1);
    double num_real = num_den * box_vol;
    double mpw = num_real / num_sim_tot;

    double di = (x2[0]-x1[0])/(num_sim[0]-1);
    double dj = (x2[1]-x1[1])/(num_sim[1]-1);
    double dk = (x2[2]-x1[2])/(num_sim[2]-1);

    particles.reserve(num_sim_tot);

    for(int i=0;i<num_sim[0];i++){
        for(int j=0;j<num_sim[1];j++){
            for(int k=0;k<num_sim[2];k++){
                double3 pos;
                pos[0] = x1[0] + i*di;
                pos[1] = x1[1] + j*dj;
                pos[2] = x1[2] + k*dk;

                if(pos[0]==x2[0]) pos[0] -= 1e-4*di;
                if(pos[1]==x2[1]) pos[1] -= 1e-4*dj;
                if(pos[2]==x2[2]) pos[2] -= 1e-4*dk;

                double w=1;
                if(i==0 || i==num_sim[0]-1) w*=0.5;
                if(j==0 || j==num_sim[1]-1) w*=0.5;
                if(k==0 || k==num_sim[2]-1) w*=0.5;

                double3 vel {0,0,0};
                addParticle(pos,vel,mpw*w);
            }
        }
    }
}