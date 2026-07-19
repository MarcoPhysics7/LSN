/*
 *  Numerical Simulation Laboratory - Esercitazione 10
 *  TSP con Algoritmo Genetico, parallelizzato con MPI: GA "a continenti".
 *
 *  Ogni rank MPI e' un continente indipendente (stesso codice, seed diverso).
 *  Ogni N_MIGR generazioni tutti i continenti si scambiano il loro migliore
 *  individuo con un'unica comunicazione collettiva (MPI_Allgather): ognuno
 *  riceve i migliori di tutti gli altri e li usa per rimpiazzare i suoi
 *  individui peggiori (solo se migliorano davvero).
 *
 *  Uso:   mpirun -np 11 ./tsp_mpi.exe INPUT/input_message.dat
 */

#include <fstream>
#include <iostream>
#include <string>

#include <cstdio>

#include <mpi.h>

#include "citymap.h"
#include "parameters.h"
#include "population.h"
#include "random.h"

int main(int argc, char* argv[]) {
  MPI_Init(&argc, &argv);
  int rank = 0, nproc = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nproc);

  if (argc != 2) {
    if (rank == 0) std::cerr << "Uso: mpirun -np N " << argv[0] << " <file_di_input>" << std::endl;
    MPI_Finalize();
    return 1;
  }

  try {
    //  parametri 
    Parameters par;
    par.read(argv[1]);

    // Ogni continente pesca una riga diversa di RNG/Primes -> sequenze indipendenti.
    par.seed_line += rank;
    // Ogni continente scrive nella propria sottocartella: niente sovrascritture.
    par.outdir += "/rank" + std::to_string(rank);

    {
      std::ofstream probe(par.outdir + "/.probe");
      if (!probe.is_open()) {
        std::cerr << "[rank " << rank << "] ERRORE: la cartella '" << par.outdir
                  << "' non esiste.\n"
                  << "        Creala prima di eseguire" << par.outdir << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
      }
      probe.close();
      std::remove((par.outdir + "/.probe").c_str());
    }

    // generatore di numeri casuali (seed per-continente) 
    Random rnd;
    rnd.Initialize(par.seed_line);

    // l'ambiente: le citta' e la matrice dei costi 
    CityMap map;
    if (par.geometry == "file") {
      // Nessun numero casuale coinvolto: tutti i continenti caricano la
      // STESSA mappa (i 110 capoluoghi), condizione necessaria perche' le
      // loss scambiate via MPI siano confrontabili fra continenti.
      map.loadFromFile(par.city_file, par.loss_power);
      par.ncities = map.nCities();     // sovrascrive N_CITIES: lo decide il file
    } else {
      map.generate(par.ncities, CityMap::geometryFromString(par.geometry),
                   par.size, par.loss_power, rnd);
    }
    map.printCities(par.outdir + "/cities.dat");

    if (rank == 0) par.print();     // qui N_CITIES e' gia' quello vero (110, dal file)

    //  popolazione iniziale (gia' valutata e ordinata)
    Population pop(par, map, rnd);
    pop.measure(0);
    if (rank == 0)
      std::cout << "Generazione     0 : L_best (rank 0) = " << pop.best().loss() << std::endl;

    //  ciclo evolutivo, con migrazione periodica 
    for (int gen = 1; gen <= par.ngen; ++gen) {
      pop.evolve();
      pop.measure(gen);

      if (par.n_migr > 0 && gen % par.n_migr == 0) {
        // impacchetto il mio migliore cromosoma (lunghezza N, interi)
        std::vector<int> myBest = pop.bestGenes();
        const int N = static_cast<int>(myBest.size());

        // comunicazione collettiva: tutti mandano a tutti in un colpo solo.
        //    allBest[r*N .. r*N+N-1] = migliore cromosoma del rank r.
        std::vector<int> allBest(static_cast<size_t>(nproc) * N);
        MPI_Allgather(myBest.data(), N, MPI_INT,
                      allBest.data(), N, MPI_INT, MPI_COMM_WORLD);

        // spacchetto, escludo il mio, passo il resto alla popolazione locale
        std::vector<std::vector<int>> candidates;
        candidates.reserve(nproc - 1);
        for (int r = 0; r < nproc; ++r) {
          if (r == rank) continue;
          candidates.emplace_back(allBest.begin() + r * N, allBest.begin() + (r + 1) * N);
        }
        pop.importCandidates(candidates);
      }

      if (rank == 0 && gen % 50 == 0)
        std::cout << "Generazione " << gen << " : L_best (rank 0) = " << pop.best().loss() << std::endl;
    }

    // risultati locali
    pop.finalize();

    // rnd.SaveSeed() scrive sempre su RNG/seed.out (percorso fisso, non
    // parametrizzato per rank) : con 11 processi che lo scrivono insieme si
    // rischia criticità. Non serve per questo esercizio, quindi lo salva solo rank 0.
    if (rank == 0) rnd.SaveSeed();

    //  minimo assoluto fra tutti i continenti 
    double myMin = pop.best().loss();
    double globalMin = 0.0;
    MPI_Reduce(&myMin, &globalMin, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD);
    if (rank == 0)
      std::cout << "\n Minimo assoluto su tutti i " << nproc
                << " continenti: " << globalMin << " " << std::endl;

  } catch (const std::exception& e) {
    std::cerr << "[rank " << rank << "] ERRORE: " << e.what() << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
    return 1;
  }

  MPI_Finalize();
  return 0;
}
