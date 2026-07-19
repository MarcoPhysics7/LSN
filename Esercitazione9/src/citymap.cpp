#include "citymap.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

CityMap::Geometry CityMap::geometryFromString(const std::string& s) { //sceglie la geometria del problema dall'input
  if (s == "circle" || s == "CIRCLE") return Geometry::Circle;
  if (s == "square" || s == "SQUARE") return Geometry::Square;
  throw std::runtime_error("CityMap: geometria sconosciuta -> " + s);
}

void CityMap::generate(int ncities, Geometry geo, double size, int power, Random& rnd) { //genera le città casuali sulla geometria e calcola la loss
  m_n = ncities;
  m_power = power;
  m_x.resize(m_n);
  m_y.resize(m_n);

  for (int i = 0; i < m_n; ++i) {
    if (geo == Geometry::Circle) {
      // Un punto uniforme SULLA circonferenza: basta un angolo uniforme in [0,2pi).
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

void CityMap::printCities(const std::string& filename) const { //stampa le posizioni nelle città
  std::ofstream out(filename);
  out << "# city_index    x    y" << std::endl;
  out << std::fixed << std::setprecision(8);
  for (int i = 0; i < m_n; ++i)
    out << i + 1 << "   " << m_x[i] << "   " << m_y[i] << std::endl;
}
