#ifndef __CityMap__
#define __CityMap__

#include <string>
#include <vector>

#include "random.h"

/*
  CityMap = l'ambiente del problema.

  Contiene:
    - le posizioni delle N citta',
    - la matrice (simmetrica) dei costi d(i,j) = |c_i - c_j|^power.

  Il calcolo della loss di un cromosoma richiede N distanze, e nel
  ciclo evolutivo la loss viene ricalcolata O(N_pop * N_gen) volte. Precalcolare
  le N^2/2 distanze una volta sola trasforma ogni valutazione in N semplici
  letture da memoria.

  Ho usato la funzione costo L1
      L^(1) = sum_i |x_i - x_{i+1}|          (power = 1)
  ma il codice supporta anche
      L^(2) = sum_i |x_i - x_{i+1}|^2        (power = 2)
  cambiando un solo parametro nel file di input.
*/
class CityMap {

public:
  enum class Geometry { Circle, Square };

  CityMap() = default;

  // Genera ncities citta' e costruisce la matrice dei costi.
  //   Circle : uniformemente su una circonferenza di raggio `size`
  //   Square : uniformemente dentro un quadrato di lato `size` centrato nell'origine
  void generate(int ncities, Geometry geo, double size, int power, Random& rnd);

  int    nCities() const { return m_n; }
  double x(int i)   const { return m_x[i]; }
  double y(int i)   const { return m_y[i]; }

  // costo del "lato" fra la citta' i e la citta' j (gia' elevato a `power`)
  double cost(int i, int j) const { return m_cost[i * m_n + j]; }

  void printCities(const std::string& filename) const;

  static Geometry geometryFromString(const std::string& s);

private:
  int m_n = 0;
  int m_power = 1;
  std::vector<double> m_x, m_y;
  std::vector<double> m_cost;   // matrice N x N linearizzata
};

#endif // __CityMap__
