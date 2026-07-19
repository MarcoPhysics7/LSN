CXX = g++
CXXFLAGS = -Wall -O3 -std=c++11

TARGET = main.exe
OBJ = main.o funzioni.o random.o

all: data $(TARGET)

data:
	mkdir -p data

$(TARGET): $(OBJ)
	$(CXX) $(OBJ) -o $(TARGET)

main.o: main.cpp funzioni.h RNG/random.h
	$(CXX) $(CXXFLAGS) -c main.cpp -o main.o

funzioni.o: funzioni.cpp funzioni.h RNG/random.h
	$(CXX) $(CXXFLAGS) -c funzioni.cpp -o funzioni.o

random.o: RNG/random.cpp RNG/random.h
	$(CXX) $(CXXFLAGS) -c RNG/random.cpp -o random.o

run: all
	./$(TARGET)

clean:
	rm -f *.o $(TARGET) RNG/seed.out
	rm -f data/*.dat