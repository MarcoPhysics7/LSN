#include <cmath>
#include <fstream>
#include <iostream>
#include "funzioni.h"

using namespace std;

double error(double av, double av2, int n) {
    return n == 0 ? 0 : sqrt((av2 - av * av) / n);
}

double norm_squared(double x, double y, double z) {
    return x * x + y * y + z * z;
}

double theta(Random &rnd) {
    return acos(1 - 2 * rnd.Rannyu());
}

void rw_discrete(Random &rnd, int M, int N, int L, int n, int a) {

    double sum;
    double ave;
    double av2;
    double sum_prog;
    double sum_prog2;

    ofstream fout{"data/3D_RW_discrete.dat"};
    double x[6] = {0., 0., 0., 0., 0., 0.};

    for (int i = 1; i <= n; i++) {
        sum_prog = 0;
        sum_prog2 = 0;
        for (int j = 0; j < N; j++) {
            sum = 0;
            for (int k = 0; k < L; k++) {
                x[0] = x[1] = x[2] = x[3] = x[4] = x[5] = 0.;
                for (int l = 0; l < i; l++) {
                    x[int(rnd.Rannyu(0, 6))] += a;
                }
                sum += norm_squared(x[0] - x[3], x[1] - x[4], x[2] - x[5]);
            }
            ave = sum / L;
            av2 = ave * ave;
            sum_prog += ave;
            sum_prog2 += av2;
        }
        sum_prog /= double(N);
        sum_prog2 /= double(N);
        double r2_err = error(sum_prog, sum_prog2, N-1);
        double rms = sqrt(sum_prog);
        double rms_err = r2_err / (2. * rms);

        fout << i << " " << rms << " " << rms_err << '\n';
    }

    fout.close();
}

void rw_continuum(Random &rnd, int M, int N, int L, int n, int a) {

    double sum;
    double ave;
    double av2;
    double sum_prog;
    double sum_prog2;

    double x, y, z;
    double theta_ = 0., phi_ = 0.;

    ofstream fout{"data/3D_RW_continuum.dat"};

    for (int i = 1; i <= n; i++) {
        sum_prog = 0;
        sum_prog2 = 0;
        for (int j = 0; j < N; j++) {
            sum = 0;
            for (int k = 0; k < L; k++) {
                x = y = z = 0.;
                for (int l = 0; l < i; l++) {
                    theta_ = theta(rnd);
                    phi_ = 2 * M_PI * rnd.Rannyu();
                    x += a * sin(theta_) * cos(phi_);
                    y += a * sin(theta_) * sin(phi_);
                    z += a * cos(theta_);
                }
                sum += norm_squared(x, y, z);
            }
            ave = sum / L;
            av2 = ave * ave;
            sum_prog += ave;
            sum_prog2 += av2;
        }
        sum_prog /= double(N);
        sum_prog2 /= double(N);
        double r2_err = error(sum_prog, sum_prog2, N-1);
        double rms = sqrt(sum_prog);
        double rms_err = r2_err / (2. * rms);

        fout << i << " " << rms << " " << rms_err << '\n';
    }

    fout.close();
}