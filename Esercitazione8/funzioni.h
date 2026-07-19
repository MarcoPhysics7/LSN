#pragma once

#include"RNG/random.h"
#include<iostream>
#include<fstream>
#include<cmath>
#include<string>
#include<iomanip>
#include<algorithm>
#include<vector>

using namespace std;

class VMC{

    private: 
        Random _rnd;
        //parametri variazionali
        double _mu;
        double _sigma;
        //Metropolis variables
        double _x;
        double _delta;
        int _accepted;
        int _attempted;
        //parametri Datablocking
        double _nblocks;
        double _nsteps;

        double _block_sum;
        double _global_sum;
        double _global_sum2;

    public:
        VMC();
        
        void initialize();
        void set_parameters(double mu, double sigma);//setta media e devstd dell'ansatz di psi
        void set_metropolis_step(double delta);//definisce lunghezza del passo metropolis

        double psi(double x); //calcola la funzione d'onda
        double psi2(double x);//calcola il modulo quadro di psi
        double potential(double x);//calcola il potenziale
        double psi_second(double x);//calcola la derivata seconda della psi
        double local_energy(double x);//calcola l'energia locale somme di laplaciano e potenziale

        void move();//mossa metropolis
        void reset_block();//agiorna i blocchi
        void measure();
        void averages(int iblk);//aggiorna data blocking

        void run();//esegue il Variational MonteCarlo

        double error(double sum, double sum2, int iblk);//errore DataBlocking
        //8.2
        void compute_energy(int nblocks, int nsteps, double &energy, double &err);
        void simulated_annealing();
        void equilibrate(int nsteps_eq);
        void write_histogram(int iblk, const vector<int>& block_hist, vector<double>& global_hist, vector<double>& global_hist2, int n_bins, double x_min, double x_max);
};
