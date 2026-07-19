#pragma once

#include <string>
#include <vector>
#include <armadillo>

#include "RNG/random.h"

struct Results {
    std::vector<double> prog_avg;
    std::vector<double> prog_err;
    double acceptance;
};

double radius(const arma::vec& p);

double pdf_100(const arma::vec& p);
double pdf_210(const arma::vec& p);

void metropolis_step_uniform(arma::vec& pos,
                             double (*pdf)(const arma::vec&),
                             Random& rnd,
                             double delta,
                             int& accepted,
                             int& attempted);

void metropolis_step_gaussian(arma::vec& pos,
                              double (*pdf)(const arma::vec&),
                              Random& rnd,
                              double sigma,
                              int& accepted,
                              int& attempted);

void equilibrate(arma::vec& pos,
                 double (*pdf)(const arma::vec&),
                 Random& rnd,
                 int n_eq,
                 double step_size,
                 bool use_gaussian,
                 int& accepted,
                 int& attempted);

Results run_simulation(const arma::vec& start,
                       double (*pdf)(const arma::vec&),
                       Random& rnd,
                       int n_blocks,
                       int steps_per_block,
                       int n_eq,
                       double step_size,
                       bool use_gaussian,
                       std::string positions_filename,
                       int save_every);

double error(const std::vector<double>& avg,
             const std::vector<double>& avg2,
             int n);

void write_results(const std::string& filename, const Results& res);


std::vector<double> equilibration_trace(const arma::vec& start,
                                        double (*pdf)(const arma::vec&),
                                        Random& rnd,
                                        int n_steps,
                                        double step_size,
                                        bool use_gaussian);

void write_trace(const std::string& filename,
                 const std::vector<double>& trace);

double measure_acceptance(const arma::vec& start,
                          double (*pdf)(const arma::vec&),
                          Random& rnd,
                          int n_eq,
                          int n_steps,
                          double step_size,
                          bool use_gaussian);

void acceptance_scan(const std::string& filename,
                     const arma::vec& start,
                     double (*pdf)(const arma::vec&),
                     Random& rnd,
                     double step_min,
                     double step_max,
                     int n_points,
                     int n_eq,
                     int n_steps,
                     bool use_gaussian);
