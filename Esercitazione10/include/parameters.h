#ifndef __Parameters__
#define __Parameters__

#include <string>

/*
  Tutti i "manopole" della simulazione, lette da un file di testo con righe
  del tipo   CHIAVE  valore   (le righe che iniziano con # sono commenti).
  Tenere i parametri fuori dal codice sorgente significa poter cambiare
  geometria, dimensione della popolazione o probabilita' senza ricompilare.
*/
struct Parameters {
  // geometria del problema
  std::string geometry   = "circle";  // "circle" | "square" | "file"
  int    ncities         = 34;
  double size            = 1.0;       // raggio (circle) oppure lato (square); ignorato se geometry == "file"
  int    loss_power      = 1;         // 1 -> L^(1) ; 2 -> L^(2)
  int    canonical       = 1;         // 1 -> impone g_1 < g_{N-1} (rimuove la degenerazione oraria/antioraria)
  std::string city_file  = "";        // usato solo se geometry == "file" (es. INPUT/cap_prov_ita.dat)

  // algoritmo genetico
  int    npop            = 1000;      // numero di individui
  int    ngen            = 1000;      // numero di generazioni
  int    nelite          = 2;         // individui migliori copiati tali e quali
  int    nimmigrants     = 0;         // individui casuali immessi ad ogni generazione (anti-collasso)
  double selection_p     = 3.0;       // esponente dell'operatore di selezione
  double p_cross         = 0.7;
  double p_mut_swap      = 0.08;
  double p_mut_shift     = 0.08;
  double p_mut_block     = 0.08;
  double p_mut_inversion = 0.08;

  // ESERCITAZIONE 10: parallelizzazione MPI a "continenti"
  // Ogni N_MIGR generazioni tutti i rank si scambiano il loro migliore
  // individuo (MPI_Allgather in main.cpp). N_MIGR <= 0, oppure > N_GEN,
  // significa "nessuna migrazione" (continenti indipendenti).
  int    n_migr           = 0;

  // numeri casuali e output
  // I file del generatore (RNG/Primes, RNG/seed.in) sono fissati dentro RNG/random.cpp:
  // qui scegliamo solo QUALE riga di RNG/Primes usare.
  // In ex10 main.cpp somma il rank MPI a questo valore, cosi' ogni continente
  // pesca una riga diversa -> sequenze pseudo-casuali indipendenti fra i continenti.
  int         seed_line  = 0;         // riga del file Primes -> sequenza indipendente
  std::string outdir     = "OUTPUT/circle";

  // Legge il file, sovrascrivendo i default qui sopra.
  void read(const std::string& filename);
  void print() const;
};

#endif // __Parameters__
