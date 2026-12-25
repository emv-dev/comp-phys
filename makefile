CXX ?= g++
OPT ?= -O2
CXXFLAGS ?= $(OPT) -Wall

.PHONY: all test plt pltacc clean

all: syrup accuracy

vec.o: vec.h vec.cpp
	$(CXX) $(CXXFLAGS) -c vec.cpp

rk10.o: rk10.h rk10.cpp vec.h
	$(CXX) $(CXXFLAGS) -c rk10.cpp

# Two galaxies (point masses) spiralling together under drag.
syrup: galaxieswithsyrup.cpp vec.o rk10.o
	$(CXX) $(CXXFLAGS) vec.o rk10.o galaxieswithsyrup.cpp -o syrup

syrupgalaxies.dat: syrup
	./syrup > /dev/null

plt: syrupgalaxies.dat plotgalaxies.plt
	gnuplot plotgalaxies.plt

# Error of RK10 against exact exponentials, for several growth rates.
accuracy: test_accuracy.cpp rk10.o vec.o
	$(CXX) $(CXXFLAGS) vec.o rk10.o test_accuracy.cpp -o accuracy

accuracy.dat: accuracy
	./accuracy > /dev/null

pltacc: accuracy.dat
	gnuplot pltacc.plt

check_rk10: tests/check_rk10.cpp rk10.o vec.o
	$(CXX) $(CXXFLAGS) vec.o rk10.o tests/check_rk10.cpp -o check_rk10

test: check_rk10
	./check_rk10

clean:
	rm -f *.o syrup accuracy check_rk10 *.dat rk10.bak
