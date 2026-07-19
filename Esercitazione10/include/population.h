#ifndef __Population__
#define __Population__

#include <fstream>
#include <vector>

#include "citymap.h"
#include "individual.h"
#include "parameters.h"
#include "random.h"

/*
  Population = il motore dell'algoritmo genetico.

  Ciclo evolutivo di una generazione:

      popolazione ordinata per loss crescente
                 |
                 v
      [elitismo] i primi n_elite individui passano intatti
                 |
                 v
      while (nuova popolazione non piena):
            selezione di due genitori  (bias verso i migliori)
            crossover  con prob. p_c   (altrimenti i figli sono copie)
            mutazioni  con prob. p_m^(i) su ciascun figlio
            check() dei figli
                 |
                 v
      valutazione della loss + riordinamento

  Ogni operatore e' costruito in modo da NON poter violare i vincoli:
  non serve mai "riparare" un individuo.

  ESERCITAZIONE 10: la popolazione resta identica a ex9. L'unica aggiunta e'
  importCandidates(), usata da main.cpp ogni N_MIGR generazioni per innestare
  nella popolazione locale i migliori individui ricevuti dagli altri
  continenti via MPI_Allgather.
*/
class Population {

public:
  Population(const Parameters& par, const CityMap& map, Random& rnd);

  void evolve();                       // avanza di una generazione
  void measure(int generation);        // scrive best loss e <L> sulla meta' migliore
  void finalize();                     // stampa il miglior cammino e chiude i file

  const Individual& best() const { return m_pop[0]; }

  //  ESERCITAZIONE 10: migrazione fra continenti (MPI) 
  // Geni del miglior individuo locale, da spedire agli altri rank.
  std::vector<int> bestGenes() const { return m_pop[0].genes(); }
  double bestLoss() const { return m_pop[0].loss(); }
  // Riceve i cromosomi migliori importati dagli altri continenti (gia'
  // decodificati da main.cpp), li valuta con la MIA mappa (stesse citta' per
  // tutti, quindi le loss sono direttamente confrontabili), e sostituisce i
  // peggiori individui locali con quelli importati, SOLO se sono davvero
  // migliori. L'elite non viene mai toccata.
  void importCandidates(const std::vector<std::vector<int>>& candidates);

private:
  int  select() const;                                   // indice di un genitore
  void crossover(const Individual& mum, const Individual& dad,
                 Individual& son1, Individual& son2);
  void mutate(Individual& ind);
  void evaluateAndSort();
  void assertValid(const Individual& ind, const char* where) const;

  const Parameters& m_par;
  const CityMap&    m_map;
  Random&           m_rnd;

  std::vector<Individual> m_pop;       // popolazione corrente (sempre ordinata)
  std::vector<Individual> m_next;      // buffer per la nuova generazione

  std::ofstream m_lossFile;
};

#endif // __Population__
