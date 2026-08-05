#include "output.h"

#include "species.h"

#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <vector>

using namespace std;

void Output::fields(World &world, vector<Species> &species) {
	stringstream name;
	name<<"results/fields_" << setfill('0') << setw(5) << world.getTs() <<".vti";

    /*open output file*/
    ofstream out(name.str());
   	if (!out.is_open()) {cerr<<"Could not open "<<name.str()<<endl;return;}

	/*ImageData is vtk format for structured Cartesian meshes*/
	out<<"<VTKFile type=\"ImageData\">\n";
	double3 x0 = world.getX0();
	double3 dh = world.getDh();
	out<<"<ImageData Origin=\""<<x0[0]<<" "<<x0[1]<<" "<<x0[2]<<"\" ";
	out<<"Spacing=\""<<dh[0]<<" "<<dh[1]<<" "<<dh[2]<<"\" ";
	out<<"WholeExtent=\"0 "<<world.ni-1<<" 0 "<<world.nj-1<<" 0 "<<world.nk-1<<"\">\n";
	
	/*output data stored on nodes (point data)*/
	out<<"<PointData>\n";

	/*node volumes, scalar*/
	out<<"<DataArray Name=\"NodeVol\" NumberOfComponents=\"1\" format=\"ascii\" type=\"Float64\">\n";
	out<<world.node_volumes;
	out<<"</DataArray>\n";

	/*potential, scalar*/
	out<<"<DataArray Name=\"V\" NumberOfComponents=\"1\" format=\"ascii\" type=\"Float64\">\n";
	out<<world.V;
	out<<"</DataArray>\n";

	/*charge density, scalar*/
	out<<"<DataArray Name=\"rho\" NumberOfComponents=\"1\" format=\"ascii\" type=\"Float64\">\n";
	out<<world.rho;
	out<<"</DataArray>\n";
	
	/*electric field, 3 component vector*/
	out<<"<DataArray Name=\"ef\" NumberOfComponents=\"3\" format=\"ascii\" type=\"Float64\">\n";
	out<<world.ef;
	out<<"</DataArray>\n";

	for(Species &sp : species) {
		out<<"<DataArray Name=\"nd." << sp.name << "\" NumberOfComponents=\"1\" format=\"ascii\" type=\"Float64\">\n";
		out<<sp.den;
		out<<"</DataArray>\n";
	}
	
	/*close out tags*/
	out<<"</PointData>\n";
	out<<"</ImageData>\n";
	out<<"</VTKFile>\n";
 	out.close();
}


void Output::screenOutput(World &world, std::vector<Species> &species) {
	cout << "ts: " << world.getTs();
	for(Species &sp : species) {
		cout << setprecision(3) << "\t " << sp.name << ":" << sp.getNumberOfParticles();
	}
	cout << endl;
}

namespace Output {
	std::ofstream f_diag;
}
void Output::diagOutput(World &world, std::vector<Species> &species) {
	using namespace Output;

	if(!f_diag.is_open()) {
		f_diag.open("runtime_diag.csv");
		f_diag << std::scientific << std::setprecision(15);
		f_diag << "ts,time,wall_time";
		for(Species &sp : species) {
			f_diag << ",mp_count." << sp.name << ",real_count." << sp.name
				   << ",px." << sp.name << ",py." << sp.name << ",pz." << sp.name
				   << ",ke." << sp.name;
		}
		f_diag << ",pe,me" << endl;
	}

	f_diag << world.getTs() << "," << world.getTime() << "," << world.getWallTime();

	double me = 0.0;
	for(Species &sp : species) {
		double ke = sp.getKE();
		me += ke;
		double3 mom = sp.getMomentum();

		f_diag << "," << sp.getNumberOfParticles() << "," << sp.getRealParticleCount()
			   << "," << mom[0] << "," << mom[1] << "," << mom[2]
			   << "," << ke;
	}

	double pe = world.getPE();
	me += pe;
	f_diag << "," << pe << "," << me << "\n";

	if(world.getTs() % 25 == 0) f_diag.flush();
}