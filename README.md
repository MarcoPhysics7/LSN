# Numerical Simulation Laboratory (LSN)

My solutions to the exercises of the **Numerical Simulation Laboratory** course (Physics, University of Milan).
The simulations are written in **C++** (with **MPI** for the parallel parts); the analysis, plots and discussion
of the results are in **Jupyter notebooks** (Python), and the last two exercises use **Keras** for neural networks.

## 📑 Exercises

Each folder `EsercitazioneN/` contains:
- `Exercise_NN.ipynb` — **my report**: results, plots and discussion (start here)
- `LSN_Exercises_NN.ipynb` — the original assignment text
- the C++ source code, `Makefile`, input files and simulation output

| # | Topic | Methods |
|---|---|---|
| [1](Esercitazione1) | Testing the pseudo-random number generator, Central Limit Theorem, Buffon's needle estimate of π | χ² test, uniform / exponential / Cauchy-Lorentz sampling |
| [2](Esercitazione2) | Monte Carlo integration and 3D random walks (lattice and continuum) | Uniform vs importance sampling, diffusive √n law |
| [3](Esercitazione3) | Pricing European call/put options in the Black–Scholes model | Geometric Brownian motion, direct and discretised sampling |
| [4](Esercitazione4) | Molecular Dynamics of a Lennard-Jones system (NVE) | Relaxation to Maxwell–Boltzmann, equilibration, time reversal |
| [5](Esercitazione5) | Sampling the Hydrogen atom orbitals ψ₁₀₀ and ψ₂₁₀ | Metropolis algorithm, uniform vs Gaussian transitions |
| [6](Esercitazione6) | 1D Ising model: energy, heat capacity, susceptibility, magnetisation | Metropolis vs Gibbs sampling |
| [7](Esercitazione7) | Lennard-Jones fluid in the liquid phase: energy, pressure, g(r) | Monte Carlo NVT and Molecular Dynamics NVE |
| [8](Esercitazione8) | Ground state of a particle in a 1D double-well potential | Variational Monte Carlo, simulated annealing of the parameters |
| [9](Esercitazione9) | Travelling Salesman Problem: 34 cities on a circle and in a square | Genetic algorithm (selection, crossover, mutations, elitism) |
| [10](Esercitazione10) | TSP on the 110 Italian provincial capitals | Parallel genetic algorithm with MPI ("continents" model with migrations) |
| [11](Esercitazione11) | Regression of noisy data: linear, polynomial and 2D functions | Feed-forward neural networks (Keras) |
| [12](Esercitazione12) | Recognition of handwritten digits (MNIST) and of my own digits drawn in GIMP | Deep neural networks and CNNs (Keras) |

## ⚙️ How to run

**Requirements:** a C++11 compiler and `make`; an MPI implementation (e.g. Open MPI) for exercise 10;
Python 3 with `numpy`, `matplotlib`, `jupyter` and `tensorflow`/`keras` for the notebooks.

```bash
cd Esercitazione9      # or any exercise folder that has a Makefile
make                   # compile
make run               # run the simulations (or: ./tsp.exe INPUT/input_circle.dat)
```

Exercise 10 (MPI, 11 processes):

```bash
cd Esercitazione10
make run
```

Then open the corresponding `Exercise_NN.ipynb` to reproduce the plots.

## 🛠️ Stack

C++ · MPI · Make · Python · NumPy · Matplotlib · TensorFlow / Keras · Jupyter
