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
*/
class Population {

public:
  Population(const Parameters& par, const CityMap& map, Random& rnd);

  void evolve();                       // avanza di una generazione
  void measure(int generation);        // scrive best loss e <L> sulla meta' migliore
  void finalize();                     // stampa il miglior cammino e chiude i file

  const Individual& best() const { return m_pop[0]; }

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
