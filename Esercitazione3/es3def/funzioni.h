#pragma once

#include "RNG/random.h"

double error(double av, double av2, int n);

void option_direct(Random &rnd, int M, int N, int L,
                   double S0, double T, double K, double r, double sigma);

void option_discrete(Random &rnd, int M, int N, int L,
                     double S0, double T, double K, double r, double sigma);

