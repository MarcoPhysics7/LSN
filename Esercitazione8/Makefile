CXX = g++
CXXFLAGS = -O3 -std=c++17 -Wall -Wextra
CPPFLAGS = -I. -IRNG

TARGET = simulator.exe

OBJ = main.o funzioni.o RNG/random.o

all: $(TARGET)

$(TARGET): $(OBJ)
	$(CXX) $(OBJ) -o $(TARGET)

main.o: main.cpp funzioni.h RNG/random.h
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c main.cpp -o main.o

funzioni.o: funzioni.cpp funzioni.h RNG/random.h
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c funzioni.cpp -o funzioni.o

RNG/random.o: RNG/random.cpp RNG/random.h
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c RNG/random.cpp -o RNG/random.o

clean:
	rm -f *.o RNG/*.o $(TARGET)

remove:
	rm -f OUTPUT/*.dat

.PHONY: all clean remove