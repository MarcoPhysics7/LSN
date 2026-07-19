#ifndef __CityMap__
#define __CityMap__

#include <string>
#include <vector>

#include "random.h"

/*

  ESERCITAZIONE 10: oltre alle geometrie sintetiche (cerchio/quadrato) di ex9,
  la mappa puo' essere caricata da file (loadFromFile), con le coordinate reali
  (longitudine, latitudine) dei 110 capoluoghi di provincia italiani.
*/
class CityMap {

public:
  enum class Geometry { Circle, Square };

  CityMap() = default;

  // Genera ncities citta' e costruisce la matrice dei costi.
  //   Circle : uniformemente su una circonferenza di raggio `size`
  //   Square : uniformemente dentro un quadrato di lato `size` centrato nell'origine
  void generate(int ncities, Geometry geo, double size, int power, Random& rnd);

  // Legge le citta' reali da file (due colonne: longitudine  latitudine, una
  // riga per citta', nessuna intestazione) e costruisce la matrice dei costi
  // con la distanza geografica corretta (vedi nota sopra). Deterministico:
  // nessun numero casuale coinvolto, quindi tutti i rank MPI caricano la
  // STESSA mappa a partire dallo stesso file.
  void loadFromFile(const std::string& filename, int power);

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
