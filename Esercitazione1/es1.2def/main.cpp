#include <iostream>
#include "RNG/random.h"
#include "funzioni.h"

using namespace std;

int main(){

    Random rnd;
    rnd.Initialize();

    int scelta;

    //parametri simulazione
    int N[4] = {1, 2, 10, 100}; //numero di termini in S_N
    int M = 10000; //estrazioni totali

    //parametro pdf esponenziale
    double lambda = 1.0;
    //parametri pdf Cauchy-Lorentz
    double mu = 0.0;
    double sigma = 1.0;

    cout << "Scegli cosa eseguire:" << endl;
    cout << "1 -> uniforme" << endl;
    cout << "2 -> esponenziale" << endl;
    cout << "3 -> lorentziana" << endl;
    cout << "4 -> tutto" << endl;
    cin >> scelta;

    if(scelta == 1){
        uniform(rnd, M, N);
    }
    else if(scelta == 2){
        exponential(rnd, M, N, lambda);
    }
    else if(scelta == 3){
        lorentzian(rnd, M, N, mu, sigma);
    }
    else if(scelta == 4){
        uniform(rnd, M, N);
        exponential(rnd, M, N, lambda);
        lorentzian(rnd, M, N, mu, sigma);
    }
    else{
        cerr << "Scelta non valida" << endl;
        return 1;
    }

    return 0;
}