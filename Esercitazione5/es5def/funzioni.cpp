#include "funzioni.h"

#include <cmath>
#include <fstream>
#include <iostream>

double radius(const arma::vec& p) {
    return std::sqrt(arma::dot(p, p));
}

double pdf_100(const arma::vec& p) {
    const double r = radius(p);
    return (1.0 / M_PI) * std::exp(-2.0 * r); //|psi100|^2
}

double pdf_210(const arma::vec& p) {
    const double r = radius(p);
    return (1.0 / (32.0 * M_PI)) * p(2) * p(2) * std::exp(-r);//|psi210|^2
}

void metropolis_step_uniform(arma::vec& pos,
                             double (*pdf)(const arma::vec&),
                             Random& rnd,
                             double delta,
                             int& accepted,
                             int& attempted) {
    arma::vec trial = pos;

    trial(0) += rnd.Rannyu(-delta, delta);
    trial(1) += rnd.Rannyu(-delta, delta);
    trial(2) += rnd.Rannyu(-delta, delta);

    const double p_old = pdf(pos);
    const double p_new = pdf(trial);

    double alpha;
    if (p_old == 0.0) alpha = 1.0;
    else alpha = std::min(1.0, p_new / p_old);

    attempted++;
    if (rnd.Rannyu() < alpha) {
        pos = trial;
        accepted++;
    }
}

void metropolis_step_gaussian(arma::vec& pos,
                              double (*pdf)(const arma::vec&),
                              Random& rnd,
                              double sigma,
                              int& accepted,
                              int& attempted) {
    arma::vec trial = pos;

    trial(0) += rnd.Gauss(0.0, sigma);
    trial(1) += rnd.Gauss(0.0, sigma);
    trial(2) += rnd.Gauss(0.0, sigma);

    const double p_old = pdf(pos);
    const double p_new = pdf(trial);

    double alpha;
    if (p_old == 0.0) alpha = 1.0;
    else alpha = std::min(1.0, p_new / p_old);

    attempted++;
    if (rnd.Rannyu() < alpha) {
        pos = trial;
        accepted++;
    }
}

void equilibrate(arma::vec& pos,
                 double (*pdf)(const arma::vec&),
                 Random& rnd,
                 int n_eq,
                 double step_size,
                 bool use_gaussian,
                 int& accepted,
                 int& attempted) {
    for (int i = 0; i < n_eq; i++) {
        if (use_gaussian) {
            metropolis_step_gaussian(pos, pdf, rnd, step_size, accepted, attempted);
        } else {
            metropolis_step_uniform(pos, pdf, rnd, step_size, accepted, attempted);
        }
    }
}

double error(const std::vector<double>& avg,
             const std::vector<double>& avg2,
             int n) {
    if (n == 0) return 0.0;
    return std::sqrt((avg2[n] - avg[n] * avg[n]) / n);
}

Results run_simulation(const arma::vec& start,
                       double (*pdf)(const arma::vec&),
                       Random& rnd,
                       int n_blocks,
                       int steps_per_block,
                       int n_eq,
                       double step_size,
                       bool use_gaussian,
                       std::string positions_filename,
                       int save_every) {
    Results res;
    res.prog_avg.resize(n_blocks);
    res.prog_err.resize(n_blocks);

    std::vector<double> block_avg(n_blocks, 0.0);
    std::vector<double> avg(n_blocks, 0.0);
    std::vector<double> avg2(n_blocks, 0.0);

    arma::vec pos = start;

    int accepted = 0;
    int attempted = 0;

    std::ofstream pos_out;
    bool save_positions = !positions_filename.empty();

    if(save_positions){
        pos_out.open(positions_filename);
        if(!pos_out.is_open()){
            std::cerr << "Errore apertura file " << positions_filename << std::endl;
            exit(EXIT_FAILURE);
        }
    }

    equilibrate(pos, pdf, rnd, n_eq, step_size, use_gaussian, accepted, attempted);

    int global_step = 0;

    for (int iblk = 0; iblk < n_blocks; iblk++) {
        double sum_r = 0.0;

        for (int istep = 0; istep < steps_per_block; istep++) {
            if (use_gaussian) {
                metropolis_step_gaussian(pos, pdf, rnd, step_size, accepted, attempted);
            } else {
                metropolis_step_uniform(pos, pdf, rnd, step_size, accepted, attempted);
            }

            sum_r += radius(pos);

            if(save_positions && global_step % save_every == 0){
                pos_out << pos(0) << " " << pos(1) << " " << pos(2) << std::endl;
            }
            global_step++;
        }

        block_avg[iblk] = sum_r / double(steps_per_block);
    }

    for (int i = 0; i < n_blocks; i++) {
        for (int j = 0; j <= i; j++) {
            avg[i] += block_avg[j];
            avg2[i] += block_avg[j] * block_avg[j];
        }

        avg[i] /= double(i + 1);
        avg2[i] /= double(i + 1);

        res.prog_avg[i] = avg[i];
        res.prog_err[i] = error(avg, avg2, i);
    }

    res.acceptance = double(accepted) / double(attempted);
    return res;
}

void write_results(const std::string& filename, const Results& res) {
    std::ofstream out(filename);

    if (!out.is_open()) {
        std::cerr << "Errore apertura file " << filename << std::endl;
        return;
    }

    for (std::size_t i = 0; i < res.prog_avg.size(); i++) {
        out << i + 1 << " "
            << res.prog_avg[i] << " "
            << res.prog_err[i] << std::endl;
    }
}

std::vector<double> equilibration_trace(const arma::vec& start,
                                        double (*pdf)(const arma::vec&),
                                        Random& rnd,
                                        int n_steps,
                                        double step_size,
                                        bool use_gaussian) {
    arma::vec pos = start;
    std::vector<double> trace;
    trace.reserve(n_steps);

    int accepted = 0;
    int attempted = 0;

    for (int i = 0; i < n_steps; i++) {
        if (use_gaussian) {
            metropolis_step_gaussian(pos, pdf, rnd, step_size, accepted, attempted);
        } else {
            metropolis_step_uniform(pos, pdf, rnd, step_size, accepted, attempted);
        }

        trace.push_back(radius(pos));
    }

    return trace;
}

void write_trace(const std::string& filename,
                 const std::vector<double>& trace) {
    std::ofstream out(filename);

    if (!out.is_open()) {
        std::cerr << "Errore apertura file " << filename << std::endl;
        return;
    }

    for (std::size_t i = 0; i < trace.size(); i++) {
        out << i + 1 << " " << trace[i] << std::endl;
    }
}

double measure_acceptance(const arma::vec& start,
                          double (*pdf)(const arma::vec&),
                          Random& rnd,
                          int n_eq,
                          int n_steps,
                          double step_size,
                          bool use_gaussian) {
    arma::vec pos = start;

    int accepted = 0;
    int attempted = 0;

    // Equilibration
    equilibrate(pos, pdf, rnd, n_eq, step_size, use_gaussian, accepted, attempted);

    // Reset counters after equilibration
    accepted = 0;
    attempted = 0;

    for (int i = 0; i < n_steps; i++) {
        if (use_gaussian) {
            metropolis_step_gaussian(pos, pdf, rnd, step_size, accepted, attempted);
        } else {
            metropolis_step_uniform(pos, pdf, rnd, step_size, accepted, attempted);
        }
    }

    if (attempted == 0) return 0.0;
    return double(accepted) / double(attempted);
}

void acceptance_scan(const std::string& filename,
                     const arma::vec& start,
                     double (*pdf)(const arma::vec&),
                     Random& rnd,
                     double step_min,
                     double step_max,
                     int n_points,
                     int n_eq,
                     int n_steps,
                     bool use_gaussian) {
    std::ofstream out(filename);

    if (!out.is_open()) {
        std::cerr << "Errore apertura file " << filename << std::endl;
        return;
    }

    for (int i = 0; i < n_points; i++) {
        double step = step_min + i * (step_max - step_min) / double(n_points - 1);
        double acc = measure_acceptance(start, pdf, rnd, n_eq, n_steps, step, use_gaussian);
        out << step << " " << acc << std::endl;
    }
}