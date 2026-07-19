#include "individual.h"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <numeric>

Individual::Individual(int ncities) : m_genes(ncities), m_loss(0.0) {
  std::iota(m_genes.begin(), m_genes.end(), 0);   // [0,1,2,...,N-1]
}

Individual::Individual(std::vector<int> genes, const CityMap& map)
  : m_genes(std::move(genes)), m_loss(0.0) {
  computeLoss(map);
}


//  VINCOLI

bool Individual::check() const {
  const int N = nCities();
  if (N == 0) return false;
  if (m_genes[0] != 0) return false;                  // vincolo (c): parto sempre dalla citta' 0

  // vincolo (a): ogni citta' compare esattamente una volta.
  // Uso un vettore di flag: O(N) invece di O(N^2).
  std::vector<bool> seen(N, false);
  for (int g : m_genes) {
    if (g < 0 || g >= N) return false;                // indice fuori range
    if (seen[g]) return false;                        // citta' ripetuta
    seen[g] = true;
  }
  return true;
}


//  FITNESS

void Individual::computeLoss(const CityMap& map) {
  const int N = nCities();
  double sum = 0.0;
  for (int i = 0; i < N; ++i)
    sum += map.cost(m_genes[i], m_genes[(i + 1) % N]);   // il %N chiude il cammino
  m_loss = sum;
}


//  OPERATORI DI MUTAZIONE
//  Tutti agiscono solo sulla coda (posizioni 1..N-1) e in modo ciclico,
//  quindi per costruzione restituiscono sempre una permutazione valida.


//mescola uniformemente la coda. Usato per la popolazione iniziale.
void Individual::shuffle(Random& rnd) {
  const int N = nCities();
  for (int i = N - 1; i > 1; --i) {
    int j = rnd.RannyuDiscrete(1, i);
    std::swap(m_genes[i], m_genes[j]);
  }
}

// (1) Scambio di una coppia di citta'.
//     [1,2,3,4,5] -> [1,2,4,3,5]
void Individual::mutSwap(Random& rnd) {
  const int L = tailLength();
  if (L < 2) return;
  int a = rnd.RannyuDiscrete(0, L - 1);
  int b = rnd.RannyuDiscrete(0, L - 1);
  std::swap(tail(a), tail(b));
}

// (2) Shift di +n posizioni di un blocco di m citta' contigue.
//     Idea: prendo la finestra ciclica di lunghezza w = m+n che inizia dal blocco
//     ( = [B (m geni) | C (n geni)] ) e la ruoto a sinistra di m posizioni,
//     ottenendo [C | B]: il blocco B si e' spostato in avanti di n posizioni.
void Individual::mutShift(Random& rnd) {
  const int L = tailLength();
  if (L < 2) return;
  int m = rnd.RannyuDiscrete(1, L - 1);          // lunghezza del blocco
  int n = rnd.RannyuDiscrete(1, L - m);          // entita' dello shift
  int s = rnd.RannyuDiscrete(0, L - 1);          // inizio del blocco (ciclico)
  const int w = m + n;

  std::vector<int> buf(w);
  for (int k = 0; k < w; ++k) buf[k] = tail(s + k);
  std::rotate(buf.begin(), buf.begin() + m, buf.end());
  for (int k = 0; k < w; ++k) tail(s + k) = buf[k];
}

// (3) Scambio di due blocchi disgiunti di m citta' contigue.
//     Con m <= L/2 e un offset fra i due inizi compreso in [m, L-m] i blocchi
//     non possono sovrapporsi, quindi lo scambio elemento per elemento e' sicuro.
void Individual::mutBlockExchange(Random& rnd) {
  const int L = tailLength();
  if (L < 4) return;
  int m = rnd.RannyuDiscrete(1, L / 2);
  if (L - m < m) return;                          // nessun offset ammissibile
  int s1  = rnd.RannyuDiscrete(0, L - 1);
  int off = rnd.RannyuDiscrete(m, L - m);
  for (int k = 0; k < m; ++k) std::swap(tail(s1 + k), tail(s1 + off + k));
}

// (4) Inversione dell'ordine di m citta' contigue.
//     [1,2,3,4,5] -> [1,4,3,2,5]
//     Cambia solo 2 lati del cammino
//     ed e' la mossa che sbroglia gli incroci del percorso.
void Individual::mutInversion(Random& rnd) {
  const int L = tailLength();
  if (L < 2) return;
  int m = rnd.RannyuDiscrete(2, L);
  int s = rnd.RannyuDiscrete(0, L - 1);
  for (int k = 0; k < m / 2; ++k) std::swap(tail(s + k), tail(s + m - 1 - k));
}


//  FORMA CANONICA
//  Fissare g_0 = 0 lascia una degenerazione residua di ordine 2: la sequenza e
//  la sua inversa descrivono lo stesso cammino chiuso (verso orario/antiorario).
//  Scegliendo come rappresentante quello con g_1 < g_{N-1} l'ambiguita' sparisce.
//  Effetto collaterale utile: due genitori che sono lo stesso cammino con verso
//  opposto non possono piu' generare, via crossover, figli pessimi.

void Individual::canonicalize() {
  const int N = nCities();
  if (N < 3) return;
  if (m_genes[1] > m_genes[N - 1])
    std::reverse(m_genes.begin() + 1, m_genes.end());
}


//  OUTPUT

void Individual::print(const std::string& filename, const CityMap& map) const {
  std::ofstream out(filename);
  out << "# city_index    x    y   (l'ultima riga ripete la prima: il cammino e' chiuso)" << std::endl;
  out << std::fixed << std::setprecision(8);
  for (int i = 0; i <= nCities(); ++i) {
    int c = m_genes[i % nCities()];
    out << c + 1 << "   " << map.x(c) << "   " << map.y(c) << std::endl;
  }
}
