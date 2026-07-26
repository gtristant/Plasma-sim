#include <vector>
#include <iostream>
#include <fstream>

#include <algorithm>

#include <math.h>

namespace Const {
    const double QE = 1.602176565e-19; // C, electron charge
    const double EPS0 = 8.85418782e-12; // C/V/m, vac . permittivity
    const double ME = 9.10938215e-31; // kg, electron mass
}

using namespace std;
using namespace Const;

using dvector = vector<double>;

void solvePotentialTridiagonal(const dvector &rho, dvector &V, double dx);
bool solvePotentialGSSOR(const dvector &rho, dvector &V, double dx,
    int maxIter = 5000);

void computeElectricField(const dvector &V, dvector &ef, double dx,
    bool secondOrder = true);

double getLogicalCoordinate(double x, double dx,
    double x0 = 0.0);
double interpolateField(double logicalCoord, const dvector &field);

bool outputGridCSV(double x0, double dx, const dvector &V, 
    const dvector &rho, const dvector &ef);

int main() {
    const int ni = 21; // number of nodes
    const double x0 = 0.0;
    const double x1 = 0.1;
    const double dx = (x1 - x0) / (ni - 1);

    dvector rho(ni, QE * 1e12); // charge density
    dvector ef(ni, 0.0); // electric field
    dvector V(ni, 0.0); // potential

    solvePotentialGSSOR(rho, V, dx);
    computeElectricField(V, ef, dx, true);

    double m = ME;
    double q = -QE;
    double x = 4 * dx;
    double v = 0;

    double dt = 1e-10; // time step

    double logicalCoord = getLogicalCoordinate(x, dx, x0);
    double E_p = interpolateField(logicalCoord, ef);
    v -= 0.5 * (q / m) * E_p * dt;

    double V_max = V[0];
    for(int i = 1; i < ni; ++i) {
        if(V[i] > V_max) V_max = V[i];
    }

    ofstream file("trajectory.csv");
    if (!file.is_open()) {
        cerr << "Error opening file for writing." << endl;
        return -1;
    }
    file << "Time,Position,Velocity,Kinetic Energy,Potential Energy,Mechanical Energy\n";

    // Leapfrog integration
    v -= 0.5 * (q / m) * E_p * dt;

    double x_prev = x;
    for(int step = 0; step < 4000; ++step) {
        double logicalCoord = getLogicalCoordinate(x, dx, x0);
        E_p = interpolateField(logicalCoord, ef);

        x_prev = x;
        v += (q / m) * E_p * dt;
        x += v * dt;

        double V_p = interpolateField(getLogicalCoordinate(0.5 * (x + x_prev), dx, x0), V);
        double ke = 0.5 * m * v * v / QE; // in eV
        double pe = q * (V_p - V_max) / QE; // in eV
        double me = ke + pe; // mechanical energy

        file << step * dt << "," << x << "," << v << "," << ke << "," << pe << "," << me << "\n";

        if(step % 1000 == 0) {
            cout << "Time: " << step * dt << ", Position: " << x << ", Velocity: " << v
                 << ", Kinetic Energy: " << ke << ", Potential Energy: " << pe << ", Mechanical Energy: " << me << endl;
        }
    }
    outputGridCSV(x0, dx, V, rho, ef);

    return 0;
}

void solvePotentialTridiagonal(const dvector &rho, dvector &V, double dx) {
    const int ni = V.size();
    
    dvector a(ni); // sub-diagonal
    dvector b(ni); // diagonal
    dvector c(ni); // super-diagonal
    dvector d(ni); // right-hand side vector

    double dx2 = dx * dx;
    for(int i = 0; i < ni; ++i) {
        if(i == 0) {
            a[i] = 1.0 / dx2;
            b[i] = 1.0 / dx2;
            c[i] = 0.0;
            d[i] = 0;
        } else if(i == ni - 1) {
            a[i] = 0.0;
            b[i] = 1.0 / dx2;
            c[i] = 1.0 / dx2;
            d[i] = 0;
        }
        else {
            a[i] = 1.0 / dx2;
            b[i] = -2.0 / dx2;
            c[i] = 1.0 / dx2;
            d[i] = -rho[i] / EPS0;
        }
    }
    
    // Forward sweep
    c[0] = c[0] / b[0];
    d[0] = d[0] / b[0];
    for(int i = 1; i < ni; ++i) {
        c[i] = c[i] / (b[i] - a[i] * c[i - 1]);
        d[i] = (d[i] - a[i] * d[i-1]) / (b[i] - a[i] * c[i-1]);
    }

    // Back substitution
    V[ni - 1] = d[ni - 1];
    for(int i = ni - 2; i >= 0; --i) {
        V[i] = d[i] - c[i] * V[i+1];
    }

}

bool solvePotentialGSSOR(const dvector &rho, dvector &V, double dx,
    int maxIter) {
    const int ni = V.size();
    const double w = 1.4; // relaxation factor

    double L2_norm = 0.0;
    double dx2 = dx * dx;

    for(int k = 0; k < maxIter; k++) {
        V[0] = 0.0;

        V[0] = -(V[2] - 4 * V[1]) / 3;
        V[ni-1] = 0.0;

        // Gauss-Seidel
        for(int i = 1; i < ni - 1; ++i) {
            double V_new = 0.5 * (V[i-1] + V[i+1] + dx2 * rho[i] / EPS0);
            V[i] = (1 - w) * V[i] + w * V_new; // SOR
        }

        if(k % 50 == 0) {
            double norm = 0.0;

            for(int i = 1; i < ni - 1; ++i) {
                double Ri = -rho[i] / EPS0 - (V[i-1] - 2 * V[i] + V[i+1]) / dx2;
                norm += Ri * Ri;
            }

            L2_norm = sqrt(norm / ni);
            if(L2_norm < 1e-6) {
                cout << "Converged after " << k << " iterations." << endl;
                return true;
            }
        }
    }

    cout << "Did not converge after " << maxIter << " iterations. L2 norm = " << L2_norm << endl;
    return false;
}

void computeElectricField(const dvector &V, dvector &ef, double dx,
    bool secondOrder) {
    const int ni = V.size();

    // Central difference for interior points
    for(int i = 1; i < ni - 1; i++) {
        ef[i] = -(V[i+1] - V[i-1]) / (2 * dx);
    }

    if(secondOrder) {
        ef[0] = -(V[2] - 4 * V[1] + 3 * V[0]) / (2 * dx); // Second-order forward difference
        ef[ni-1] = -(3 * V[ni-1] - 4 * V[ni-2] + V[ni-3]) / (2 * dx); // Second-order backward difference
    } else {
        ef[0] = -(V[1] - V[0]) / dx; // First-order forward difference
        ef[ni-1] = -(V[ni-1] - V[ni-2]) / dx; // First-order backward difference
    }
}

double getLogicalCoordinate(double x, double dx, double x0) {
    return (x - x0) / dx;
}
double interpolateField(double logicalCoord, const dvector &field) {
    int i = floor(logicalCoord);
    //if(i < 0) i = 0;
    double frac = logicalCoord - i;

    return (1 - frac) * field[i] + frac * field[i + 1];
}

bool outputGridCSV(double x0, double dx, const dvector &V, 
    const dvector &rho, const dvector &ef) {
    ofstream file("result.csv");
    if (!file.is_open()) {
        cerr << "Error opening file for writing." << endl;
        return false;
    }

    file << "x,V,rho,ef\n";
    for (size_t i = 0; i < V.size(); ++i) {
        double x = x0 + i * dx;
        file << x << "," << V[i] << "," << rho[i] << "," << ef[i] << "\n";
    }

    return true;
}