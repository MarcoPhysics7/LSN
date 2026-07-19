#pragma once

#include "RNG/random.h"

void uniform(Random &rnd, int M, int nsum[]);
void exponential(Random &rnd, int M, int nsum[], double lambda);
void lorentzian(Random &rnd, int M, int nsum[], double mu, double sigma);
