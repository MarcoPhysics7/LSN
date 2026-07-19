#include <fstream>
#include <iostream>

#include <cstdio>

#include "citymap.h"
#include "parameters.h"
#include "population.h"
#include "random.h"

int main(int argc, char* argv[]) {
  if (argc != 2) {
    std::cerr << "Uso: " << argv[0] << " <file_di_input>" << std::endl;
    return 1;
  }

  try {
    //parametri
    Parameters par;
    par.read(argv[1]);
    par.print();
    // La cartella di output deve esistere, faccio un check
    {
      std::ofstream probe(par.outdir + "/.probe");
      if (!probe.is_open()) {
        std::cerr << "ERRORE: la cartella '" << par.outdir << "' non esiste.\n"
                  << "        Creala prima di eseguire " << par.outdir << std::endl;
        return 1;
      }
      probe.close();
      std::remove((par.outdir + "/.probe").c_str());
    }

    //generatore di numeri casuali
    // Initialize(line) legge RNG/Primes e RNG/seed.in 
    Random rnd;
    rnd.Initialize(par.seed_line);

    //le citta' e la matrice dei costi
    CityMap map;
    map.generate(par.ncities, CityMap::geometryFromString(par.geometry),
                 par.size, par.loss_power, rnd);
    map.printCities(par.outdir + "/cities.dat");

    //popolazione iniziale (gia' valutata e ordinata)
    Population pop(par, map, rnd);
    pop.measure(0);
    std::cout << "Generazione     0 : L_best = " << pop.best().loss() << std::endl;

    //ciclo evolutivo 
    for (int gen = 1; gen <= par.ngen; ++gen) {
      pop.evolve();
      pop.measure(gen);
      if (gen % 50 == 0)
        std::cout << "Generazione " << gen << " : L_best = " << pop.best().loss() << std::endl;
    }

    // risultati 
    pop.finalize();
    rnd.SaveSeed();              

  } catch (const std::exception& e) {
    std::cerr << "ERRORE: " << e.what() << std::endl;
    return 1;
  }

  return 0;
}
