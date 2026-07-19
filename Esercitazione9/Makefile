
#  Makefile 
#
#    make            compila l'eseguibile tsp.exe
#    make run        crea le cartelle di output ed esegue le due simulazioni
#    make clean      rimuove oggetti ed eseguibile
#    make cleanout   svuota le cartelle di output


CXX      := g++
CXXFLAGS := -std=c++11 -O3 -Wall -Wextra -Iinclude -IRNG
LDFLAGS  :=

SRCDIR   := src
RNGDIR   := RNG

SRC      := $(wildcard $(SRCDIR)/*.cpp) $(RNGDIR)/random.cpp
OBJ      := $(SRC:.cpp=.o)
HDR      := $(wildcard include/*.h) $(RNGDIR)/random.h
EXE      := tsp.exe

# controllo di sanita': se manca src/ il linker darebbe un errore 
ifeq ($(wildcard $(SRCDIR)/main.cpp),)
$(error Non trovo $(SRCDIR)/main.cpp. Sei nella cartella radice del progetto? \
La struttura attesa e': Makefile, src/, include/, RNG/, INPUT/, OUTPUT/)
endif
ifeq ($(wildcard $(RNGDIR)/random.cpp),)
$(error Non trovo $(RNGDIR)/random.cpp)
endif

.PHONY: all run clean cleanout

all: $(EXE)

$(EXE): $(OBJ)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

# ogni .o dipende da tutti gli header: ricompilo se cambio un'interfaccia
%.o: %.cpp $(HDR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

run: $(EXE)
	@mkdir -p OUTPUT/circle OUTPUT/square OUTPUT/square_naive
	./$(EXE) INPUT/input_circle.dat
	./$(EXE) INPUT/input_square.dat
	./$(EXE) INPUT/input_square_naive.dat

clean:
	@rm -f $(SRCDIR)/*.o $(RNGDIR)/*.o $(EXE)

cleanout:
	@rm -f OUTPUT/circle/* OUTPUT/square/* OUTPUT/square_naive/*
