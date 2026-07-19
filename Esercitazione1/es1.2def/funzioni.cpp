#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include "funzioni.h"

using namespace std;

// TLC con distribuzione uniforme
void uniform(Random &rnd, int M, int nsum[]){

    ofstream fout;
    double sum;

    for(int i = 0; i < 4; i++){
        fout.open("data/Uniform" + to_string(nsum[i]) + ".dat");
        for(int j = 0; j < M; j++){
            sum = 0;
            for(int k = 0; k < nsum[i]; k++){
                sum += rnd.Rannyu();
            }
            fout << sum / nsum[i] << endl;
        }
        fout.close();
    }
}

// TLC con distribuzione esponenziale
void exponential(Random &rnd, int M, int nsum[], double lambda){

    ofstream fout;
    double sum;

    for(int i = 0; i < 4; i++){
        fout.open("data/Exponential" + to_string(nsum[i]) + ".dat");
        for(int j = 0; j < M; j++){
            sum = 0;
            for(int k = 0; k < nsum[i]; k++){
                sum += rnd.Exponential(lambda);
            }
            fout << sum / nsum[i] << endl;
        }
        fout.close();
    }
}

// TLC con distribuzione lorentziana
void lorentzian(Random &rnd, int M, int nsum[], double mu, double sigma){

    ofstream fout;
    double sum;

    for(int i = 0; i < 4; i++){
        fout.open("data/Lorentzian" + to_string(nsum[i]) + ".dat");
        for(int j = 0; j < M; j++){
            sum = 0;
            for(int k = 0; k < nsum[i]; k++){
                sum += rnd.Lorentzian(mu, sigma);
            }
            fout << sum / nsum[i] << endl;
        }
        fout.close();
    }
}