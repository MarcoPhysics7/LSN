#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include "funzioni.h"

using namespace std;

// definisco l'errore per datablocking
double error(double mean, double mean2, int n){
    return n == 0 ? 0 : sqrt((mean2 - mean*mean) / n);
}

void db_average(Random &rnd){

    // Parametri per il calcolo della media
    int M = 100000; // numero di estrazioni casuali (dev'essere multiplo di N)
    int N = 100;    // numero di blocchi
    int L = M / N;  // dimensione del blocco
    double ave = 0.0, ave2 = 0.0, sum = 0.0, prog_sum = 0.0, prog_sum2 = 0.0;

    ofstream fout("data/average.dat");

    // calcolo della media con datablocking
    for(int i = 0; i < N; i++){
        sum = 0;
        for(int j = 0; j < L; j++){
            sum += rnd.Rannyu();
        }
        ave = sum / double(L);
        ave2 = ave * ave;
        prog_sum += ave;
        prog_sum2 += ave2;

        fout << (i + 1)*L << " "
             << prog_sum / double(i+1) << " "
             << error(prog_sum / double(i+1), prog_sum2 / double(i+1), i)
             << endl;
    }

    fout.close();
}

void db_variance(Random &rnd){

    // Parametri per il calcolo della varianza
    int M = 100000; // numero di estrazioni casuali (dev'essere multiplo di N)
    int N = 100;    // numero di blocchi
    int L = M / N;  // dimensione del blocco
    double ave = 0.0, ave2 = 0.0, sum = 0.0, prog_sum = 0.0, prog_sum2 = 0.0;

    ofstream fout("data/variance.dat");

    // calcolo della media con datablocking
    for(int i = 0; i < N; i++){
        sum = 0;
        for(int j = 0; j < L; j++){
            sum += pow(rnd.Rannyu() - 0.5, 2);
        }
        ave = sum / double(L);
        ave2 = ave * ave;
        prog_sum += ave;
        prog_sum2 += ave2;

        fout << (i + 1)*L << " "
             << prog_sum / double(i+1) << " "
             << error(prog_sum / double(i+1), prog_sum2 / double(i+1), i)
             << endl;
    }

    fout.close();
}

void chi2(Random &rnd){

    ofstream fout("data/Chi2.dat");

    int M = 10000; // numero di estrazioni per test
    const int N = 100;  // numero di bin
    double expected = double(M) / double(N);

    int chi[N];
    double x, chi2_val;
    int bin_index;

    for(int j = 0; j < 10000; j++){

        for(int i = 0; i < N; i++) chi[i] = 0;

        for(int i = 0; i < M; i++){
            x = rnd.Rannyu();
            bin_index = int(x * N);
            if(bin_index == N) bin_index = N - 1;
            chi[bin_index]++;
        }

        chi2_val = 0.0;
        for(int i = 0; i < N; i++){
            chi2_val += pow(chi[i] - expected, 2) / expected;
        }

        fout << chi2_val << endl;
    }

    fout.close();
}