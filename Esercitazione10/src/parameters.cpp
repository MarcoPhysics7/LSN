#include "parameters.h"

#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

void Parameters::read(const std::string& filename) {
  std::ifstream in(filename);
  if (!in.is_open()) throw std::runtime_error("Parameters: impossibile aprire " + filename);

  std::string line;
  while (std::getline(in, line)) {
    // rimuovo i commenti in linea e salto le righe vuote
    auto hash = line.find('#');
    if (hash != std::string::npos) line = line.substr(0, hash);
    std::istringstream iss(line);
    std::string key;
    if (!(iss >> key)) continue;

    if      (key == "GEOMETRY")        iss >> geometry;
    else if (key == "N_CITIES")        iss >> ncities;
    else if (key == "SIZE")            iss >> size;
    else if (key == "LOSS_POWER")      iss >> loss_power;
    else if (key == "CANONICAL")       iss >> canonical;
    else if (key == "CITY_FILE")       iss >> city_file;
    else if (key == "N_POP")           iss >> npop;
    else if (key == "N_GEN")           iss >> ngen;
    else if (key == "N_ELITE")         iss >> nelite;
    else if (key == "N_IMMIGRANTS")    iss >> nimmigrants;
    else if (key == "SELECTION_P")     iss >> selection_p;
    else if (key == "P_CROSS")         iss >> p_cross;
    else if (key == "P_MUT_SWAP")      iss >> p_mut_swap;
    else if (key == "P_MUT_SHIFT")     iss >> p_mut_shift;
    else if (key == "P_MUT_BLOCK")     iss >> p_mut_block;
    else if (key == "P_MUT_INVERSION") iss >> p_mut_inversion;
    else if (key == "N_MIGR")          iss >> n_migr;
    else if (key == "SEED_LINE")       iss >> seed_line;
    else if (key == "OUTPUT_DIR")      iss >> outdir;
    else std::cerr << "Parameters: chiave ignota '" << key << "' (ignorata)" << std::endl;
  }

  if (loss_power != 1 && loss_power != 2)
    throw std::runtime_error("Parameters: LOSS_POWER deve essere 1 o 2");
  if (geometry == "file" && city_file.empty())
    throw std::runtime_error("Parameters: GEOMETRY=file richiede CITY_FILE");
  if (geometry != "file" && (npop < 4 || ncities < 4))
    throw std::runtime_error("Parameters: N_POP e N_CITIES troppo piccoli");
  if (npop < 4)
    throw std::runtime_error("Parameters: N_POP troppo piccolo");
  if (nelite < 0 || nelite >= npop)
    throw std::runtime_error("Parameters: N_ELITE fuori range");
}

void Parameters::print() const {
  std::cout << "================ PARAMETRI ================\n"
            << " geometria      : " << geometry   << " (size = " << size << ")\n"
            << " citta'         : " << ncities    << (geometry == "file" ? "  (da CITY_FILE, override automatico)" : "") << "\n"
            << " loss           : L^(" << loss_power << ")\n"
            << " forma canonica : " << (canonical ? "si" : "no") << "\n"
            << " popolazione    : " << npop       << "\n"
            << " generazioni    : " << ngen       << "\n"
            << " elitismo       : " << nelite     << "\n"
            << " immigrati      : " << nimmigrants << "\n"
            << " selezione p    : " << selection_p << "\n"
            << " p_crossover    : " << p_cross    << "\n"
            << " p_mut (sw/sh/bl/inv): " << p_mut_swap << " / " << p_mut_shift
            << " / " << p_mut_block << " / " << p_mut_inversion << "\n"
            << " N_MIGR         : " << (n_migr > 0 ? std::to_string(n_migr) : std::string("mai (continenti indipendenti)")) << "\n"
            << " output         : " << outdir     << "\n"
            << "==========================================" << std::endl;
}
