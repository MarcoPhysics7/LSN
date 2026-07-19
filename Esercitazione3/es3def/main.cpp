#include <iostream>
#include "funzioni.h"
#include "RNG/random.h"

using namespace std;

int main(){
    Random rnd;
    rnd.Initialize();

    int scelta;

    int M = 1000000;
    int N = 100;
    int L = M / N;

    double S0 = 100.0;
    double T = 1.0;
    double K = 100.0;
    double r = 0.1;
    double sigma = 0.25;

    cout << "Scegli cosa eseguire:" << endl;
    cout << "1 -> call/put direct" << endl;
    cout << "2 -> call/put discrete" << endl;
    cout << "3 -> tutto" << endl;
    cin >> scelta;

    if(scelta == 1){
        option_direct(rnd, M, N, L, S0, T, K, r, sigma);
    }
    else if(scelta == 2){
        option_discrete(rnd, M, N, L, S0, T, K, r, sigma);
    }
    else if(scelta == 3){
        option_direct(rnd, M, N, L, S0, T, K, r, sigma);
        option_discrete(rnd, M, N, L, S0, T, K, r, sigma);
    }
    else{
        cerr << "Scelta non valida" << endl;
        return 1;
    }

    return 0;
}