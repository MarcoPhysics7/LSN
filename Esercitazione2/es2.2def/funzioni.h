#pragma once

#include "RNG/random.h"

double error(double av, double av2, int n);
double norm_squared(double x, double y, double z);
double theta(Random &rnd);

void rw_discrete(Random &rnd, int M, int N, int L, int n, int a);
void rw_continuum(Random &rnd, int M, int N, int L, int n, int a);

