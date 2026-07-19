#include <iostream>
#include "funzioni.h"
#include "RNG/random.h"

using namespace std;

int main(){

    Random rnd;
    rnd.Initialize();

    // parametri simulazione
    int M = 1000000;
    int N = 100;
    double d = 1.0;
    double L = 0.5;

    buffon(rnd, M, N, d, L);

    return 0;
}