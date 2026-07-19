#include <iostream>
#include "funzioni.h"
#include "RNG/random.h"

using namespace std;

int main() {
    Random rnd;
    rnd.Initialize();

    int scelta;

    int M = 100000;
    int N = 100;
    int L = M / N;
    int n = 100;
    int a = 1;

    cout << "Scegli cosa eseguire:" << endl;
    cout << "1 -> random walk discreto 3D" << endl;
    cout << "2 -> random walk continuo 3D" << endl;
    cout << "3 -> tutto" << endl;
    cin >> scelta;

    if (scelta == 1) {
        rw_discrete(rnd, M, N, L, n, a);
    }
    else if (scelta == 2) {
        rw_continuum(rnd, M, N, L, n, a);
    }
    else if (scelta == 3) {
        rw_discrete(rnd, M, N, L, n, a);
        rw_continuum(rnd, M, N, L, n, a);
    }
    else {
        cerr << "Scelta non valida" << endl;
        return 1;
    }

    return 0;
}