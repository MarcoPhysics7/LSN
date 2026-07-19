#pragma once

#include "RNG/random.h"

double error(double av, double av2, int n);
double length(double x, double y);

void buffon(Random &rnd, int M, int N, double d, double L);
