#pragma once

#include "RNG/random.h"

double error(double av, double av2, int n);
double p_x(double x);
double AR_p(Random &rnd);

void integral_uniform(Random &rnd, int M, int N, int L);
void integral_importance(Random &rnd, int M, int N, int L);
void integral_importance_ar(Random &rnd, int M, int N, int L);
