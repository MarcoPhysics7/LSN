#include <iomanip>
#include <iostream>
#include <armadillo>

#include "RNG/random.h"
#include "funzioni.h"

int main() {
    Random rnd;
    rnd.Initialize();

    const int n_blocks = 100;
    const int steps_per_block = 10000;
    const int n_eq = 10000; //passi termalizzazione della catena di Markov

    const double delta_100_uniform = 1.2; //lunghezza del passo uniform
    const double delta_210_uniform = 2.8; //lunghezza del passo uniform

    const double sigma_100_gauss = 0.75; //sigma passo gaussiano
    const double sigma_210_gauss = 1.8; //sigma passo gussiano

    //posizioni iniziali del metropolis
    const arma::vec start_100 = {0.0, 0.0, 0.0}; 
    const arma::vec start_210 = {0.0, 0.0, 0.0};

    const Results res_100_uniform =
        run_simulation(start_100, pdf_100, rnd, n_blocks, steps_per_block, n_eq,
                       delta_100_uniform, false, "data/orbital_u_100.dat", 10);

    const Results res_210_uniform =
        run_simulation(start_210, pdf_210, rnd, n_blocks, steps_per_block, n_eq,
                       delta_210_uniform, false, "data/orbital_u_210.dat", 10);

    const Results res_100_gauss =
        run_simulation(start_100, pdf_100, rnd, n_blocks, steps_per_block, n_eq,
                       sigma_100_gauss, true, "data/orbital_g_100.dat", 10);

    const Results res_210_gauss =
        run_simulation(start_210, pdf_210, rnd, n_blocks, steps_per_block, n_eq,
                       sigma_210_gauss, true, "data/orbital_g_210.dat", 10);

    write_results("data/r_100_uniform.dat", res_100_uniform);
    write_results("data/r_210_uniform.dat", res_210_uniform);
    write_results("data/r_100_gauss.dat", res_100_gauss);
    write_results("data/r_210_gauss.dat", res_210_gauss);

    std::cout << std::fixed << std::setprecision(6);

    std::cout << " UNIFORM TRANSITION " << std::endl;
    std::cout << "1s acceptance rate  = " << res_100_uniform.acceptance << std::endl;
    std::cout << "1s <r> final        = " << res_100_uniform.prog_avg.back()
              << " +- " << res_100_uniform.prog_err.back()
              << "   exact = 1.5" << std::endl << std::endl;

    std::cout << "2p acceptance rate  = " << res_210_uniform.acceptance << std::endl;
    std::cout << "2p <r> final        = " << res_210_uniform.prog_avg.back()
              << " +- " << res_210_uniform.prog_err.back()
              << "   exact = 5.0" << std::endl << std::endl;

    std::cout << " GAUSSIAN TRANSITION " << std::endl;
    std::cout << "1s acceptance rate  = " << res_100_gauss.acceptance << std::endl;
    std::cout << "1s <r> final        = " << res_100_gauss.prog_avg.back()
              << " +- " << res_100_gauss.prog_err.back()
              << "   exact = 1.5" << std::endl << std::endl;

    std::cout << "2p acceptance rate  = " << res_210_gauss.acceptance << std::endl;
    std::cout << "2p <r> final        = " << res_210_gauss.prog_avg.back()
              << " +- " << res_210_gauss.prog_err.back()
              << "   exact = 5.0" << std::endl << std::endl;


    // EQUILIBRATION TRACES
    const int n_trace_steps = 5000;

    const arma::vec start_near = {0.0, 0.0, 0.0};
    const arma::vec start_far  = {100.0, 100.0, 100.0};

    auto trace_100_near = equilibration_trace(start_near, pdf_100, rnd,
                                              n_trace_steps, delta_100_uniform, false);
    auto trace_100_far  = equilibration_trace(start_far, pdf_100, rnd,
                                              n_trace_steps, delta_100_uniform, false);

    auto trace_210_near = equilibration_trace(start_near, pdf_210, rnd,
                                              n_trace_steps, delta_210_uniform, false);
    auto trace_210_far  = equilibration_trace(start_far, pdf_210, rnd,
                                              n_trace_steps, delta_210_uniform, false);

    write_trace("data/equil_100_near.dat", trace_100_near);
    write_trace("data/equil_100_far.dat",  trace_100_far);
    write_trace("data/equil_210_near.dat", trace_210_near);
    write_trace("data/equil_210_far.dat",  trace_210_far);

    // ACCEPTANCE SCAN
    const int n_scan_points = 25;
    const int n_eq_scan = 5000;
    const int n_steps_scan = 20000;

    acceptance_scan("data/acceptance_100_uniform.dat", start_near, pdf_100, rnd,
                    0.2, 3.0, n_scan_points, n_eq_scan, n_steps_scan, false);

    acceptance_scan("data/acceptance_210_uniform.dat", start_near, pdf_210, rnd,
                    0.5, 5.0, n_scan_points, n_eq_scan, n_steps_scan, false);

    acceptance_scan("data/acceptance_100_gauss.dat", start_near, pdf_100, rnd,
                    0.1, 2.0, n_scan_points, n_eq_scan, n_steps_scan, true);

    acceptance_scan("data/acceptance_210_gauss.dat", start_near, pdf_210, rnd,
                    0.3, 3.5, n_scan_points, n_eq_scan, n_steps_scan, true);
    
    rnd.SaveSeed();
    return 0;
}
