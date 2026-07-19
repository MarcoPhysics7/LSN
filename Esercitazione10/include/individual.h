#ifndef __Individual__
#define __Individual__

#include <string>
#include <vector>

#include "citymap.h"
#include "random.h"

/*
  Individual = un singolo cammino candidato 'cromosoma'.

  RAPPRESENTAZIONE 1D:
    m_genes = [0, g_1, g_2, ..., g_{N-1}]
  e' una permutazione degli indici {0,...,N-1} delle citta'.
  Internamente le citta' sono numerate 0..N-1 ;
  in output vengono stampate come 1..N.

  VINCOLI  del problema:
    (a) ogni citta' compare una e una sola volta;
    (b) il cammino e' chiuso: dopo g_{N-1} si torna a g_0;
    (c) g_0 = 0 sempre (la citta' di partenza e' fissata).

  Fissare
  la prima citta' elimina la degenerazione per permutazioni cicliche (N cammini
  identici) e lascia solo la degenerazione 2 dovuta al verso di percorrenza.
  Ridurre lo spazio di ricerca da N! a (N-1)!/2 rende la ricerca molto piu' efficiente.

  CONSEGUENZA PRATICA: tutti gli operatori genetici devono lavorare solo sulla
  "coda" del cromosoma, cioe' sulle posizioni 1..N-1 (L = N-1 geni mobili).
  Per evitare effetti di bordo artificiali (le posizioni 1 e N-1 sono in realta'
  entrambe adiacenti alla citta' 0 nel cammino chiuso) le mutazioni agiscono in
  modo CICLICO sulla coda: l'indice k si riferisce al gene in posizione
  1 + (k mod L).
*/
class Individual {

public:
  Individual() = default;

  // Cromosoma identita': [0,1,2,...,N-1]
  explicit Individual(int ncities);

  // ESERCITAZIONE 10: costruisce un individuo a partire da un cromosoma gia'
  // pronto (il migliore ricevuto da un altro continente via MPI_Allgather)
  // e ne calcola subito la loss con la mappa locale. Il chiamante e'
  // responsabile di passare geni validi (una permutazione con g_0 = 0): qui
  // non rifaccio check(), che spetta a chi importa il candidato.
  Individual(std::vector<int> genes, const CityMap& map);

  //  accesso 
  int  nCities() const { return static_cast<int>(m_genes.size()); }
  int  gene(int i) const { return m_genes[i]; }
  const std::vector<int>& genes() const { return m_genes; }
  std::vector<int>& genes() { return m_genes; }
  double loss() const { return m_loss; }

  //  vincoli e fitness 
  // check(): true se il cromosoma soddisfa (a) e (c). Da chiamare ogni volta
  // che si crea un nuovo individuo, come suggerisce la consegna.
  bool check() const;
  // computeLoss(): L^(p) del cammino chiuso, usando la matrice precalcolata.
  void computeLoss(const CityMap& map);

  //  operatori genetici di MUTAZIONE
  void shuffle(Random& rnd);          // genera la popolazione iniziale
  void mutSwap(Random& rnd);          // 1. scambio di una coppia di citta'
  void mutShift(Random& rnd);         // 2. shift di +n posizioni di m citta' contigue
  void mutBlockExchange(Random& rnd); // 3. scambio di due blocchi di m citta' contigue
  void mutInversion(Random& rnd);     // 4. inversione dell'ordine di m citta' contigue

  // Rappresentante canonico della coppia {cammino, cammino invertito}:
  // impone g_1 < g_{N-1} invertendo, se serve, tutta la coda.
  // La loss e' invariante (e' lo stesso cammino percorso al contrario):
  // serve solo a dimezzare lo spazio di ricerca a (N-1)!/2.
  void canonicalize();

  void print(const std::string& filename, const CityMap& map) const;

private:
  std::vector<int> m_genes;
  double m_loss = 0.0;

  //  aritmetica ciclica sulla coda 
  int tailLength() const { return nCities() - 1; }          // L
  int& tail(int k) {                                        // gene in posizione ciclica k
    int L = tailLength();
    return m_genes[1 + ((k % L) + L) % L];
  }
};

// Ordinamento della popolazione: loss crescente => l'individuo migliore e' in posizione 0.
inline bool operator<(const Individual& a, const Individual& b) { return a.loss() < b.loss(); }

#endif // __Individual__
