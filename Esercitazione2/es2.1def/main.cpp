#include <iostream>
#include "funzioni.h"
#include "RNG/random.h"

using namespace std;

int main() {
    Random rnd;
    rnd.Initialize();

    int scelta;
    //parametri datablocking
    int M = 100000;
    int N = 100;
    int L = M / N;

    cout << "Scegli cosa eseguire:" << endl;
    cout << "1 -> integrazione uniforme" << endl;
    cout << "2 -> importance sampling con cumulativa inversa" << endl;
    cout << "3 -> importance sampling con acceptance-rejection" << endl;
    cout << "4 -> tutto" << endl;
    cin >> scelta;

    if (scelta == 1) {
        integral_uniform(rnd, M, N, L);
    }
    else if (scelta == 2) {
        integral_importance(rnd, M, N, L);
    }
    else if (scelta == 3) {
        integral_importance_ar(rnd, M, N, L);
    }
    else if (scelta == 4) {
        integral_uniform(rnd, M, N, L);
        integral_importance(rnd, M, N, L);
        integral_importance_ar(rnd, M, N, L);
    }
    else {
        cerr << "Scelta non valida" << endl;
        return 1;
    }

    return 0;
}