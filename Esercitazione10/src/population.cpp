#include "population.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>


//  COSTRUZIONE DELLA POPOLAZIONE INIZIALE
//  Ogni individuo parte dall'identita' [0,1,...,N-1] e viene mescolato con
//  shuffle(). Cosi' tutti gli individui sono
//  permutazioni valide che partono dalla citta' 0: i vincoli valgono gia' al
//  passo zero.

Population::Population(const Parameters& par, const CityMap& map, Random& rnd)
  : m_par(par), m_map(map), m_rnd(rnd) {

  m_pop.reserve(par.npop);
  for (int i = 0; i < par.npop; ++i) {
    Individual ind(par.ncities);
    ind.shuffle(m_rnd);
    if (par.canonical) ind.canonicalize();
    assertValid(ind, "popolazione iniziale");
    m_pop.push_back(ind);
  }
  m_next.reserve(par.npop);

  evaluateAndSort();

  m_lossFile.open(par.outdir + "/loss.dat");
  if (!m_lossFile.is_open())
    throw std::runtime_error("Population: impossibile scrivere in " + par.outdir +
                             " (la cartella esiste?)");
  m_lossFile << "# generation   L_best   <L>_best_half" << std::endl;
}

void Population::assertValid(const Individual& ind, const char* where) const {
  if (!ind.check())
    throw std::runtime_error(std::string("Vincoli violati in: ") + where);
}


//  VALUTAZIONE + ORDINAMENTO
//  Dopo il sort la popolazione e' ordinata per loss crescente: m_pop[0] e' il
//  miglior individuo. Tutto l'operatore di selezione si appoggia a questo fatto.

void Population::evaluateAndSort() {
  for (auto& ind : m_pop) ind.computeLoss(m_map);
  std::sort(m_pop.begin(), m_pop.end());
}


//  SELEZIONE  
//      j = int( M * r^p ),   r ~ U[0,1),  p > 1
//
//  Se p = 1 la selezione e' uniforme. Per p > 1 la variabile r^p si accumula
//  vicino a 0, quindi vengono scelti preferenzialmente gli indici bassi, cioe'
//  gli individui con loss minore. La densita' di probabilita' dell'indice
//  normalizzato u = j/M e'  f(u) = u^(1/p - 1)/p : diverge in u=0.
//  p controlla la "pressione selettiva": p grande = convergenza rapida ma
//  rischio di perdita di diversita' (minimi locali); p ~ 1 = ricerca lenta.
// ---------------------------------------------------------------------------
int Population::select() const {
  double r = m_rnd.Rannyu();
  int j = static_cast<int>(m_par.npop * std::pow(r, m_par.selection_p));
  if (j >= m_par.npop) j = m_par.npop - 1;
  return j;
}


//  CROSSOVER ordinato a un punto 
//
//   madre  [ 1, 2, 3 | 4, 5 ]        figlio1 = [1,2,3] + {4,5} nell'ordine
//   padre  [ 1, 5, 4 | 3, 2 ]                   in cui compaiono nel padre -> [1,2,3,5,4]
//                                    figlio2 = [1,5,4] + {2,3} nell'ordine
//                                              in cui compaiono nella madre -> [1,5,4,2,3]
//
//  Perche' funziona: la testa e' gia' una permutazione parziale senza ripetizioni;
//  la coda viene riempita con esattamente le citta' mancanti, prese una sola
//  volta. Il figlio e' quindi automaticamente una permutazione valida, e poiche'
//  il taglio e' sempre a cut >= 1 la citta' 0 resta in prima posizione.
//  Il crossover NON crea informazione nuova: ricombina "pezzi di cammino" gia'
//  presenti nei genitori. E' l'operatore che sfrutta (exploitation) la struttura
//  buona gia' trovata; le mutazioni sono quelle che esplorano (exploration).

void Population::crossover(const Individual& mum, const Individual& dad,
                           Individual& son1, Individual& son2) {
  const int N = m_par.ncities;
  son1 = mum;
  son2 = dad;

  if (m_rnd.Rannyu() >= m_par.p_cross) return;   // niente crossover: figli = copie

  int cut = m_rnd.RannyuDiscrete(1, N - 1);      // conservo le posizioni [0, cut)

  std::vector<bool> inSon1(N, false), inSon2(N, false);
  for (int i = 0; i < cut; ++i) {
    inSon1[mum.gene(i)] = true;
    inSon2[dad.gene(i)] = true;
  }

  int k1 = cut, k2 = cut;
  for (int i = 0; i < N; ++i) {
    int gd = dad.gene(i);                        // scorro il padre per completare il figlio 1
    if (!inSon1[gd]) son1.genes()[k1++] = gd;
    int gm = mum.gene(i);                        // e la madre per completare il figlio 2
    if (!inSon2[gm]) son2.genes()[k2++] = gm;
  }
}


//  MUTAZIONI
//  Ogni operatore viene tentato in modo indipendente con la sua probabilita'.
//  Servono a mantenere diversita' genetica ed esplorare zone dello spazio delle
//  permutazioni che il crossover da solo non puo' raggiungere.

void Population::mutate(Individual& ind) {
  if (m_rnd.Rannyu() < m_par.p_mut_swap)      ind.mutSwap(m_rnd);
  if (m_rnd.Rannyu() < m_par.p_mut_shift)     ind.mutShift(m_rnd);
  if (m_rnd.Rannyu() < m_par.p_mut_block)     ind.mutBlockExchange(m_rnd);
  if (m_rnd.Rannyu() < m_par.p_mut_inversion) ind.mutInversion(m_rnd);
}


//  UNA GENERAZIONE

void Population::evolve() {
  m_next.clear();

  // ELITISMO: i migliori n_elite individui sopravvivono senza modifiche.
  // Garantisce che la loss del migliore sia monotona non crescente: una buona
  // soluzione non puo' essere distrutta da una mutazione sfortunata.
  for (int i = 0; i < m_par.nelite; ++i) m_next.push_back(m_pop[i]);

  // RANDOM IMMIGRANTS: ad ogni generazione immetto n_imm individui completamente
  // nuovi. Sono quasi sempre pessimi e finiscono in fondo alla popolazione, ma
  // portano geni assenti: e' l'unico modo per riaprire il crossover quando la
  // popolazione e' collassata in cloni.
  const int nBreed = m_par.npop - m_par.nimmigrants;

  while (static_cast<int>(m_next.size()) < nBreed) {
    int i = select();
    int j = select();
    while (j == i) j = select();                 // genitori distinti

    Individual son1, son2;
    crossover(m_pop[i], m_pop[j], son1, son2);
    mutate(son1);
    mutate(son2);
    if (m_par.canonical) { son1.canonicalize(); son2.canonicalize(); }
    assertValid(son1, "figlio 1");
    assertValid(son2, "figlio 2");

    m_next.push_back(son1);
    if (static_cast<int>(m_next.size()) < nBreed) m_next.push_back(son2);
  }

  while (static_cast<int>(m_next.size()) < m_par.npop) {
    Individual imm(m_par.ncities);
    imm.shuffle(m_rnd);
    if (m_par.canonical) imm.canonicalize();
    assertValid(imm, "immigrato");
    m_next.push_back(imm);
  }

  m_pop.swap(m_next);
  evaluateAndSort();
}

//  ESERCITAZIONE 10: MIGRAZIONE FRA CONTINENTI
//
//  candidates contiene i cromosomi migliori ricevuti dagli altri rank (main.cpp
//  li ha gia' spacchettati dal buffer di MPI_Allgather, escludendo il mio).
//  Li valuto con la mia CityMap (e' la stessa per tutti i continenti, quindi
//  le loss sono direttamente confrontabili), li ordino, e sostituisco i miei
//  peggiori individui SOLO se il candidato importato e' davvero migliore:
//  altrimenti peggiorerei la popolazione locale inutilmente. L'elite (i primi
//  m_par.nelite, gia' i migliori in assoluto) non viene mai toccata.

void Population::importCandidates(const std::vector<std::vector<int>>& candidates) {
  if (candidates.empty()) return;

  std::vector<Individual> imported;
  imported.reserve(candidates.size());
  for (const auto& genes : candidates) {
    Individual ind(genes, m_map);
    if (m_par.canonical) ind.canonicalize();     // solo forma, non cambia la loss
    imported.push_back(ind);
  }
  std::sort(imported.begin(), imported.end());   // usa operator< (loss crescente)

  const int nSlots = static_cast<int>(m_pop.size()) - m_par.nelite;      // posizioni sostituibili
  const int k = std::min(static_cast<int>(imported.size()), nSlots);
  for (int i = 0; i < k; ++i) {
    Individual& worst = m_pop[m_pop.size() - 1 - i];   // dal fondo verso l'alto
    if (imported[i].loss() < worst.loss()) worst = imported[i];
  }
  evaluateAndSort();
}


//  MISURE:
//   - L^(1) del miglior cammino
//   - <L^(1)> mediata sulla meta' migliore della popolazione

void Population::measure(int generation) {
  const int half = m_par.npop / 2;
  double sum = 0.0;
  for (int i = 0; i < half; ++i) sum += m_pop[i].loss();

  m_lossFile << std::setw(8) << generation << "   "
             << std::fixed << std::setprecision(8)
             << m_pop[0].loss() << "   " << sum / half << std::endl;
}

void Population::finalize() {
  m_lossFile.close();

  m_pop[0].print(m_par.outdir + "/best_path.dat", m_map);

  std::ofstream route(m_par.outdir + "/best_route.dat");
  route << "# sequenza delle citta' (1-based) del miglior cammino" << std::endl;
  for (int g : m_pop[0].genes()) route << g + 1 << " ";
  route << std::endl;
  route << "# loss = " << std::setprecision(8) << m_pop[0].loss() << std::endl;

  std::cout << "\nMiglior cammino trovato (L^(" << m_par.loss_power << ") = "
            << std::fixed << std::setprecision(6) << m_pop[0].loss() << "):\n";
  for (int g : m_pop[0].genes()) std::cout << g + 1 << " ";
  std::cout << "\n" << std::endl;
}
