#include <cmath>
#include <fstream>
#include <iostream>
#include "funzioni.h"

using namespace std;

double error(double av, double av2, int n) {
    return n == 0 ? 0 : sqrt((av2 - av * av) / n);
}

double p_x(double x) {
    return 1 - sqrt(1 - x);
}

double AR_p(Random &rnd) {
    double x = rnd.Rannyu();
    double y = rnd.Rannyu(0, 3. / 2.);
    while (y > 3. / 2. * (1 - x * x)) {
        x = rnd.Rannyu();
        y = rnd.Rannyu(0, 3. / 2.);
    }
    return x;
}

void integral_uniform(Random &rnd, int M, int N, int L) {

    double sum = 0.0;
    double ave = 0.0;
    double av2 = 0.0;
    double sum_prog = 0.0;
    double sum_prog2 = 0.0;

    ofstream fout{"data/uniform.dat"};

    for (int i = 0; i < N; i++) {
        sum = 0;
        for (int j = 0; j < L; j++) {
            double x = rnd.Rannyu();
            sum += M_PI / 2. * cos(M_PI / 2. * x);
        }
        ave = sum / L;
        av2 = ave * ave;
        sum_prog += ave;
        sum_prog2 += av2;

        fout << (i + 1) << " "
             << sum_prog / double(i + 1) << " "
             << error(sum_prog / double(i + 1), sum_prog2 / double(i + 1), i)
             << '\n';
    }
}

void integral_importance(Random &rnd, int M, int N, int L) {

    double sum = 0.0;
    double ave = 0.0;
    double av2 = 0.0;
    double sum_prog = 0.0;
    double sum_prog2 = 0.0;

    ofstream fout{"data/importance_sample.dat"};

    for (int i = 0; i < N; i++) {
        sum = 0;
        for (int j = 0; j < L; j++) {
            double x = p_x(rnd.Rannyu());
            sum += M_PI / 2. * cos(M_PI / 2. * x) / (2. * (1. - x));
        }
        ave = sum / L;
        av2 = ave * ave;
        sum_prog += ave;
        sum_prog2 += av2;

        fout << (i + 1) << " "
             << sum_prog / double(i + 1) << " "
             << error(sum_prog / double(i + 1), sum_prog2 / double(i + 1), i)
             << '\n';
    }
}

void integral_importance_ar(Random &rnd, int M, int N, int L) {

    double sum = 0.0;
    double ave = 0.0;
    double av2 = 0.0;
    double sum_prog = 0.0;
    double sum_prog2 = 0.0;

    ofstream fout{"data/importance_sample2.dat"};

    for (int i = 0; i < N; i++) {
        sum = 0;
        for (int j = 0; j < L; j++) {
            double x = AR_p(rnd);
            sum += M_PI * cos(M_PI / 2. * x) / (3. * (1. - x * x));
        }
        ave = sum / L;
        av2 = ave * ave;
        sum_prog += ave;
        sum_prog2 += av2;

        fout << (i + 1) << " "
             << sum_prog / double(i + 1) << " "
             << error(sum_prog / double(i + 1), sum_prog2 / double(i + 1), i)
             << '\n';
    }
}