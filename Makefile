SHELL := /bin/bash
CXX = g++ -std=c++11 -fopenmp

DEPS = src/interpolation.h src/root_solver.h src/tov.h src/eos.h src/max_star.h
OBJ =  obj/main.o obj/interpolation.o obj/root_solver.o obj/tov.o obj/eos.o obj/max_star.o


obj/%.o: src/%.cpp $(DEPS)
	$(CXX) $< -Iinclude -c -o $@

run: $(OBJ) 
	$(CXX) $(OBJ) -Iinclude -L/usr/local/lib -lgsl -lgslcblas -o bin/tov.out

clean: 
	rm -f tov.out $(OBJ)

