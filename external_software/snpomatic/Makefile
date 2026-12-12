CXX ?= g++
CXXFLAGS ?= -O3 -fopenmp
CPPFLAGS ?=
LDFLAGS ?= -fopenmp
LIBS ?= -lm -lz

OBJS = src/global_functions.o src/TChromosome.o src/TChromosomalIndices.o src/TAlignmentOutput.o src/TChromosomeAlign.o

all: findknownsnps

findknownsnps: src/findknownsnps.o $(OBJS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LIBS)

reassemble: src/reassemble.o $(OBJS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LIBS)

variety: src/variety.o $(OBJS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LIBS)

mapcontigs: src/mapcontigs.o $(OBJS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LIBS)

ungap: src/ungap.o $(OBJS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LIBS)

src/%.o: src/%.cpp src/snpomatic.h
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@

clean:
	rm -f *.o src/*.o findknownsnps reassemble variety mapcontigs ungap
