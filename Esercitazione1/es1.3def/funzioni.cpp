#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include "funzioni.h"

using namespace std;

double error(double av, double av2, int n){
    return n == 0 ? 0 : sqrt((av2 - av*av)/n);
}

double length(double x, double y){
    return sqrt(x*x + y*y);
}

void buffon(Random &rnd, int M, int N, double d, double L){

    ofstream fout{"data/buffon.dat"};

    int N_thr = int(M/N);
    double y1;
    double x2;
    double y2;
    int N_hit;
    double pi;
    double sum_pi = 0.0;
    double sum_pi2 = 0.0;

    for(int i = 0; i < N; i++){
        N_hit = 0;
        for(int j = 0; j < N_thr; j++){
            y1 = rnd.Rannyu(0., d);

            do{
                x2 = rnd.Rannyu();
                y2 = rnd.Rannyu();
            } while(length(x2, y2) > 1);

            y2 /= length(x2, y2);
            y2 = y1 + L*y2;

            if(y2 <= 0 || y2 >= d){
                N_hit++;
            }
        }

        pi = (2*L*N_thr)/(d*N_hit);
        sum_pi += pi;
        sum_pi2 += pi*pi;

        fout << (i+1)*N_thr << " "
             << sum_pi/double(i+1) << " "
             << error(sum_pi/double(i+1), sum_pi2/double(i+1), i)
             << endl;
    }
}