CXX = g++
CXXFLAGS = -O3 -std=c++17
CPPFLAGS = -I/opt/homebrew/include
LDFLAGS = -L/opt/homebrew/lib
LDLIBS = -larmadillo

TARGET = main.exe
OBJ = main.o funzioni.o random.o

all: data $(TARGET)

data:
	mkdir -p data

$(TARGET): $(OBJ)
	$(CXX) $(OBJ) -o $(TARGET) $(LDFLAGS) $(LDLIBS)

main.o: main.cpp funzioni.h RNG/random.h
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c main.cpp -o main.o

funzioni.o: funzioni.cpp funzioni.h RNG/random.h
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c funzioni.cpp -o funzioni.o

random.o: RNG/random.cpp RNG/random.h
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c RNG/random.cpp -o random.o

run: all
	./$(TARGET)

clean:
	rm -f *.o $(TARGET) RNG/seed.out

remove:
	rm -f data/*.dat