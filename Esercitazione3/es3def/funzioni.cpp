#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include "funzioni.h"

using namespace std;

double error(double av, double av2, int n){
    return n == 0 ? 0 : sqrt((av2 - av*av)/n);
}

void option_direct(Random &rnd, int M, int N, int L,
                   double S0, double T, double K, double r, double sigma){

    double ave;
    double ave2;

    double C_prog = 0.0;
    double C_prog2 = 0.0;

    double P_prog = 0.0;
    double P_prog2 = 0.0;

    ofstream call{"data/Call_direct.dat"};
    ofstream put{"data/Put_direct.dat"};

    double Z;
    double S_T;
    double C = 0.0;
    double P = 0.0;

    for(int i = 0; i < N; i++){
        C = 0.0;
        P = 0.0;

        for(int j = 0; j < L; j++){
            Z = rnd.Gauss(0,1);
            S_T = S0 * exp((r - 0.5*sigma*sigma)*T + sigma*Z*sqrt(T));
            C += exp(-r*T) * max(0., S_T - K);
            P += exp(-r*T) * max(0., K - S_T);
        }

        ave = C / L;
        ave2 = ave * ave;
        C_prog += ave;
        C_prog2 += ave2;

        ave = P / L;
        ave2 = ave * ave;
        P_prog += ave;
        P_prog2 += ave2;

        call << (i+1)*L << " "
             << C_prog/double(i+1) << " "
             << error(C_prog/double(i+1), C_prog2/double(i+1), i) << endl;

        put << (i+1)*L << " "
            << P_prog/double(i+1) << " "
            << error(P_prog/double(i+1), P_prog2/double(i+1), i) << endl;
    }

    call.close();
    put.close();
}

void option_discrete(Random &rnd, int M, int N, int L,
                     double S0, double T, double K, double r, double sigma){

    double ave;
    double ave2;

    double C_prog = 0.0;
    double C_prog2 = 0.0;

    double P_prog = 0.0;
    double P_prog2 = 0.0;

    ofstream call{"data/Call_discrete.dat"};
    ofstream put{"data/Put_discrete.dat"};

    double Z;
    double S;
    double C = 0.0;
    double P = 0.0;

    for(int i = 0; i < N; i++){
        C = 0.0;
        P = 0.0;

        for(int j = 0; j < L; j++){
            S = S0;
            for(int k = 0; k < 100; k++){
                Z = rnd.Gauss(0,1);
                S *= exp((r - 0.5*sigma*sigma)*T/100. + sigma*Z*sqrt(T/100.));
            }
            C += exp(-r*T) * max(0., S - K);
            P += exp(-r*T) * max(0., K - S);
        }

        ave = C / L;
        ave2 = ave * ave;
        C_prog += ave;
        C_prog2 += ave2;

        ave = P / L;
        ave2 = ave * ave;
        P_prog += ave;
        P_prog2 += ave2;

        call << (i+1)*L << " "
             << C_prog/double(i+1) << " "
             << error(C_prog/double(i+1), C_prog2/double(i+1), i) << endl;

        put << (i+1)*L << " "
            << P_prog/double(i+1) << " "
            << error(P_prog/double(i+1), P_prog2/double(i+1), i) << endl;
    }

    call.close();
    put.close();
}