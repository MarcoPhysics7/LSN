#pragma once

#include "RNG/random.h"

double error(double mean, double mean2, int n);

void db_average(Random &rnd);
void db_variance(Random &rnd);
void chi2(Random &rnd);
