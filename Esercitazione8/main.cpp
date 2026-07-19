#include<iostream>
#include"RNG/random.h"
#include"funzioni.h"

using namespace std;

int main(){

    VMC vmc;


    vmc.initialize();

    vmc.simulated_annealing();

    vmc.run();

    return 0;
}