CXX      = mpicxx
CXXFLAGS = -std=c++11 -O3 -Wall -Wextra -Iinclude -IRNG

SRC   = $(wildcard src/*.cpp) RNG/random.cpp
OBJ   = $(SRC:.cpp=.o)
EXE   = tsp_mpi.exe

NPROC = 11

all: $(EXE)

$(EXE): $(OBJ)
	$(CXX) $(CXXFLAGS) $(OBJ) -o $(EXE)

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Crea tutte le sottocartelle OUTPUT/<run>/rank0 .. rank(NPROC-1)
outdirs:
	@for r in $$(seq 0 $$(($(NPROC)-1))); do \
		mkdir -p OUTPUT/no_message/rank$$r; \
		mkdir -p OUTPUT/message/rank$$r; \
	done

run: $(EXE) outdirs
	mpirun --mca btl self,vader -np $(NPROC) --oversubscribe ./$(EXE) INPUT/input_no_message.dat
	mpirun --mca btl self,vader -np $(NPROC) --oversubscribe ./$(EXE) INPUT/input_message.dat

clean:
	rm -f $(OBJ) $(EXE)

cleanout:
	rm -rf OUTPUT/no_message OUTPUT/message

.PHONY: all run outdirs clean cleanout
