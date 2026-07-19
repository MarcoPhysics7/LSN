#include "citymap.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

CityMap::Geometry CityMap::geometryFromString(const std::string& s) {
  if (s == "circle" || s == "CIRCLE") return Geometry::Circle;
  if (s == "square" || s == "SQUARE") return Geometry::Square;
  throw std::runtime_error("CityMap: geometria sconosciuta -> " + s);
}

void CityMap::generate(int ncities, Geometry geo, double size, int power, Random& rnd) {
  m_n = ncities;
  m_power = power;
  m_x.resize(m_n);
  m_y.resize(m_n);

  for (int i = 0; i < m_n; ++i) {
    if (geo == Geometry::Circle) {
      // Un punto uniforme SULLA circonferenza: angolo uniforme in [0,2pi).
      double theta = rnd.Rannyu(0.0, 2.0 * M_PI);
      m_x[i] = size * std::cos(theta);
      m_y[i] = size * std::sin(theta);
    } else {
      // Un punto uniforme DENTRO il quadrato: due coordinate uniformi indipendenti.
      m_x[i] = rnd.Rannyu(-0.5 * size, 0.5 * size);
      m_y[i] = rnd.Rannyu(-0.5 * size, 0.5 * size);
    }
  }

  // Matrice dei costi. E' simmetrica e con diagonale nulla.
  m_cost.assign(static_cast<size_t>(m_n) * m_n, 0.0);
  for (int i = 0; i < m_n; ++i) {
    for (int j = i + 1; j < m_n; ++j) {
      double dx = m_x[i] - m_x[j];
      double dy = m_y[i] - m_y[j];
      double d2 = dx * dx + dy * dy;               // distanza al quadrato
      double c  = (m_power == 2) ? d2 : std::sqrt(d2);
      m_cost[i * m_n + j] = c;
      m_cost[j * m_n + i] = c;
    }
  }
}


//  ESERCITAZIONE 10: citta' reali (110 capoluoghi di provincia italiani)
//
//  Il file ha due colonne per riga, senza intestazione:  longitudine  latitudine
//  (gradi decimali). m_x memorizza la longitudine, m_y la latitudine: servono
//  cosi' come sono anche per il plot geografico nel notebook.

void CityMap::loadFromFile(const std::string& filename, int power) {
  std::ifstream in(filename);
  if (!in.is_open())
    throw std::runtime_error("CityMap: impossibile aprire " + filename);

  m_x.clear();
  m_y.clear();
  double lon, lat;
  while (in >> lon >> lat) {
    m_x.push_back(lon);
    m_y.push_back(lat);
  }
  if (m_x.empty())
    throw std::runtime_error("CityMap: nessuna citta' letta da " + filename);

  m_n = static_cast<int>(m_x.size());
    m_power = power;

    m_cost.assign(static_cast<size_t>(m_n) * m_n, 0.0);
    for (int i = 0; i < m_n; ++i) {
      for (int j = i + 1; j < m_n; ++j) {
        double dx = m_x[i] - m_x[j];
        double dy = m_y[i] - m_y[j];
        double d2 = dx * dx + dy * dy;               // distanza al quadrato, in gradi^2
        double c  = (m_power == 2) ? d2 : std::sqrt(d2);
        m_cost[i * m_n + j] = c;
        m_cost[j * m_n + i] = c;
      }
    }
}

void CityMap::printCities(const std::string& filename) const {
  std::ofstream out(filename);
  out << "# city_index    x    y" << std::endl;
  out << std::fixed << std::setprecision(8);
  for (int i = 0; i < m_n; ++i)
    out << i + 1 << "   " << m_x[i] << "   " << m_y[i] << std::endl;
}
