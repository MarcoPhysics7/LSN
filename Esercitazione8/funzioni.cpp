#include"funzioni.h"

VMC :: VMC(){

    _mu = 1.5;
    _sigma = 1.3;

    _x = 0.0;
    _delta = 2.5;

    _accepted = 0;
    _attempted = 0;

    _nblocks = 100;
    _nsteps = 1000;

    _block_sum = 0.0;
    _global_sum = 0.0;
    _global_sum2 = 0.0;
}

void VMC :: initialize(){
    int seed[4];
    int p1,p2;

    ifstream Primes("RNG/Primes");
    if (Primes.is_open()){
        Primes >> p1 >> p2;
    }else{
        cerr << "Problem: Unable to open Primes" << endl;
        exit(EXIT_FAILURE);
    }
    Primes.close();

    ifstream input("RNG/seed.in");
    string property;

    if(input.is_open()){
        while(!input.eof()){
            input >> property;
            if (property == "RANDOMSEED"){
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                _rnd.SetRandom(seed, p1, p2);
            }
        }
        input.close();
    }else{
        cerr << "PROLEM: Unable to open seed.in" << endl;
        exit(EXIT_FAILURE);
    }
    ifstream ReadInput("INPUT/input.dat");


    if(!ReadInput.is_open()){
        cerr << "PROBLEM: Unable to open INPUT/input.dat" << endl;
        exit(EXIT_FAILURE);
    }
    //reads the simulation parameters from the inpout file
    ReadInput >> _mu;
    ReadInput >> _sigma;
    ReadInput >> _x;
    ReadInput >> _delta;
    ReadInput >> _nblocks;
    ReadInput >> _nsteps;

    ReadInput.close();

    cout << "Variational Monte Carlo initialized" << endl;
    cout << "mu = " << _mu << endl;
    cout << "sigma = " << _sigma << endl;
    cout << "initial x = " << _x << endl;
    cout << "Metropolis delta(step_length) = " << _delta << endl;
    cout << "Number of blocks = " << _nblocks << endl;
    cout << "Steps per block = " << _nsteps << endl;
}

void VMC :: set_parameters(double mu, double sigma){
    _mu = mu;
    _sigma = sigma;
}

void VMC :: set_metropolis_step(double delta){
    _delta = delta;
}

double VMC :: psi(double x){
    double g1 = exp(-pow(x - _mu, 2) / (2.0 * _sigma * _sigma));
    double g2 = exp(-pow(x + _mu, 2) / (2.0 * _sigma * _sigma));

    return g1 + g2;
}

double VMC :: psi2(double x){
    double g1 = exp(-pow(x - _mu, 2) / (_sigma * _sigma));
    double g2 = exp(-pow(x + _mu, 2) / (_sigma * _sigma));

    return g1 + g2 + 2*exp(-(x*x + _mu*_mu) / (_sigma*_sigma));
}

double VMC :: potential(double x){

    return pow(x,4) - 2.5*x*x;
}

double VMC :: psi_second(double x){
    double sigma2 = _sigma*_sigma;
    double sigma4 = sigma2*sigma2;

    double g1 = exp(-pow(x - _mu, 2) / (2.0*sigma2));
    double g2 = exp(-pow(x + _mu, 2) / (2.0 * sigma2));

    double G1 = (pow(x - _mu, 2) / sigma4 - 1.0 / sigma2) * g1;
    double G2 = (pow(x + _mu, 2) / sigma4 - 1.0 / sigma2) * g2;

    return G1 + G2;

}

double VMC :: local_energy(double x){
    double kinetic = -0.5*psi_second(x)/psi(x);
    double pot = potential(x);

    return kinetic + pot;
}

void VMC :: move(){
    double x_new = _x + _delta*(_rnd.Rannyu(-1,1));

    double acceptance = psi2(x_new) / psi2(_x);

    if(_rnd.Rannyu() < min(1.0, acceptance)){
        _x = x_new;
        _accepted++;
    }
    _attempted++;
}

void VMC :: reset_block(){

    _block_sum = 0.0;
}

void VMC :: measure(){
    double energy = local_energy(_x);
    _block_sum += energy;
}

void VMC :: averages(int iblk){

    ofstream Energy;
    Energy.open("OUTPUT/energy.dat", ios::app);

    double block_average = _block_sum / double(_nsteps);

    _global_sum += block_average;
    _global_sum2 += block_average*block_average;

    double prog_average = _global_sum / double(iblk);
    double prog_err = error(_global_sum, _global_sum2, iblk);

    Energy << setw(12) << " " << iblk
           << setw(12) << " " << block_average
           << setw(12) << " " << prog_average
           << setw(12) << " " << prog_err << endl;
    
    Energy.close();

}

double VMC :: error(double sum, double sum2, int iblk){
    if(iblk == 1){
        return 0.0;
    }else{
        return sqrt((sum2 / double(iblk) - pow(sum / double(iblk),2)) / double(iblk - 1));
    }
}

void VMC :: run(){

    int nsteps_eq = 5000;

    int n_bins = 120;
    double x_min = -3.0;
    double x_max = 3.0;
    double bin_size = (x_max - x_min) / double(n_bins);

    ofstream CleanEnergy("OUTPUT/energy.dat");
    CleanEnergy << "# BLOCK:      BLOCK_AV:    PROG_AV:     ERR:" << endl;
    CleanEnergy.close();

    ofstream CleanPositions("OUTPUT/sampled_positions.dat");
    CleanPositions << "# x" << endl;

    ofstream CleanAcceptance("OUTPUT/acceptance.dat");
    CleanAcceptance << "# BLOCK:      ACCEPTANCE" << endl;
    CleanAcceptance.close();

    ofstream CleanProb("OUTPUT/prob_density.dat");
    CleanProb << "# BLOCK:      X_CENTER:      BLOCK_DENSITY:      PROG_DENSITY:      ERR" << endl;
    CleanProb.close();

    //equilibration
    equilibrate(nsteps_eq);

    //reset counters after equilibration
    _accepted = 0;
    _attempted = 0;
    _global_sum = 0.0;
    _global_sum2 = 0.0;

    vector<double> global_hist(n_bins, 0.0);
    vector<double> global_hist2(n_bins, 0.0);

    ofstream Positions("OUTPUT/sampled_positions.dat", ios::app);
    ofstream Acceptance("OUTPUT/acceptance.dat", ios::app);
    
    //run
    for(int iblk = 1; iblk <= _nblocks; iblk++){

        reset_block();

        vector<int> block_hist(n_bins, 0);

        int accepted_old = _accepted;
        int attempted_old = _attempted;

        for(int istep = 0; istep < _nsteps; istep++){

            move();
            measure();

            Positions << _x << endl;

            int bin = int((_x - x_min) / bin_size);

            if(bin >= 0 && bin < n_bins){
                block_hist[bin]++;
            }
        }

        averages(iblk);

        double acc_block = double(_accepted - accepted_old) / double(_attempted - attempted_old);

        Acceptance << setw(12) << " " << iblk
                   << setw(12) << " " << acc_block << endl;

        write_histogram(iblk, block_hist, global_hist, global_hist2, n_bins, x_min, x_max);
    }

    Positions.close();
    Acceptance.close();

    cout << "Final VMC run completed" << endl;
    cout << "Acceptance rate = " << double(_accepted) / double(_attempted) << endl;

}

//data una coppia di m ue sigma calcola l'energia media
void VMC :: compute_energy(int nblocks, int nsteps, double &energy, double &err){
    double global_sum = 0.0;
    double global_sum2 = 0.0;

    equilibrate(1000);

    _accepted = 0;
    _attempted = 0;

    for(int iblk = 1; iblk <= nblocks; iblk++){
        _block_sum = 0.0;
        for(int istep = 0; istep < nsteps;istep++){
            move();
            measure();
        }

        double block_average = _block_sum / double(nsteps);

        global_sum += block_average;
        global_sum2 += block_average*block_average;
    }
    energy = global_sum / double(nblocks);

    if(nblocks == 1){
        err = 0.0;
    }else{
        err = sqrt((global_sum2 / double(nblocks) - energy*energy) / double(nblocks - 1));
    }
}

void VMC :: simulated_annealing(){
    //parametri SA
    double T = 1.0;
    double Tmin = 0.001;
    double alpha = 0.95;

    int n_sa_steps = 50;

    double delta_mu = 0.01;
    double delta_sigma = 0.01;

    //parametri VMC usati per l'ottimizzazione
    int nblocks_sa = 100;
    int nsteps_sa = 1000;

    ofstream SA("OUTPUT/SA.dat");
    SA << "# step:     T:     mu:     sigma:     energy:     error:" << endl;

    //energia iniziale
    double current_mu = _mu;
    double current_sigma = _sigma;

    double current_energy, current_err;
    compute_energy(nblocks_sa, nsteps_sa, current_energy, current_err);

    double best_mu = current_mu;
    double best_sigma = current_sigma;
    double best_energy = current_energy;
    double best_err = current_err;

    int sa_step = 0;

    while(T > Tmin){
        for(int istep = 0;istep < n_sa_steps;istep++){

            sa_step++;

            //propongo dei nuovi parametri
            double new_mu = current_mu + delta_mu*_rnd.Rannyu(-1.0,1.0);
            double new_sigma = current_sigma + delta_sigma*_rnd.Rannyu(-1.0,1.0);

            //sigma e mu devono essere positivi (no degnerazione dovuta alla simmetria per inversione) 
            if(new_sigma <= 0.0 || new_mu <= 0.0){
                SA << setw(12) << " " << sa_step
                   << setw(12) << " " << T
                   << setw(12) << " " << current_mu
                   << setw(12) << " " << current_sigma
                   << setw(12) << " " << current_energy
                   << setw(12) << " " << current_err << endl;
                continue;
            }

            // Calcolo energia nuova
            set_parameters(new_mu, new_sigma);

            double new_energy, new_err;
            compute_energy(nblocks_sa, nsteps_sa, new_energy, new_err);

            // Regola di accettazione Metropolis sullo spazio dei parametri
            double acceptance = exp(-(new_energy - current_energy) / T);

            if(new_energy < current_energy || _rnd.Rannyu() < acceptance){

                current_mu = new_mu;
                current_sigma = new_sigma;
                current_energy = new_energy;
                current_err = new_err;

                if(current_energy < best_energy){
                    best_mu = current_mu;
                    best_sigma = current_sigma;
                    best_energy = current_energy;
                    best_err = current_err;
                }

            }else{

                // Se rifiuto, torno ai vecchi parametri
                set_parameters(current_mu, current_sigma);
            }

            SA << setw(12) << " " << sa_step
               << setw(12) << " " << T
               << setw(12) << " " << current_mu
               << setw(12) << " " << current_sigma
               << setw(12) << " " << current_energy
               << setw(12) << " " << current_err << endl;
        }
        //abbasso la temperatura
        T *= alpha;
    }
    SA.close();

    //tengo i parametri ottimali
    set_parameters(best_mu, best_sigma);

    cout << "Simulated Annealing completed" << endl;
    cout << "Best mu = " << best_mu << endl;
    cout << "Best sigma = " << best_sigma << endl;
    cout << "Best energy = " << best_energy << " +/- " << best_err << endl;
}

void VMC :: equilibrate(int nsteps_eq){
    for(int i = 0;i < nsteps_eq;i++){
        move();
    }

}

void VMC :: write_histogram(int iblk, const vector<int>& block_hist, vector<double>& global_hist, vector<double>& global_hist2, int n_bins, double x_min, double x_max){
    
    ofstream ProbDensity("OUTPUT/prob_density.dat", ios::app);

    double bin_size = (x_max - x_min) / double(n_bins);

    for(int i = 0;i < n_bins; i++){

        double x_center = x_min + (i + 0.5)*bin_size;

        double block_density = double(block_hist[i]) / (double(_nsteps)*bin_size);

        global_hist[i] += block_density;
        global_hist2[i] += block_density*block_density;

        double prog_density = global_hist[i] / double(iblk);
        double prog_err;

        if(iblk == 1){
            prog_err = 0.0;
        }else{
            prog_err = sqrt((global_hist2[i] / double(iblk) - prog_density*prog_density) / double(iblk - 1));
        }

        ProbDensity << setw(12) << " " << iblk
                    << setw(12) << " " <<  x_center
                    << setw(12) << " " <<  block_density
                    << setw(12) << " " << prog_density
                    << setw(12) << " " << prog_err << endl;
    }

    ProbDensity.close();
}