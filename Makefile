## include build-config/Make_linux.inc
## include build-config/Make_msys2.inc
include build-config/Make_osx.inc

CXXFLAGS = -std=c++17
CPPFLAGS = -Iinclude
ifdef DEBUG
CXXFLAGS += -g -O0 -Wall -fbounds-check -pedantic -D_GLIBCXX_DEBUG
CXXFLAGS2 = $(CXXFLAGS)
else
CXXFLAGS2 = $(CXXFLAGS) -O2 -march=native -Wall
CXXFLAGS += -O3 -march=native -Wall
endif

SRCDIR = cpp
OBJDIR = build
BINDIR = build

SOURCES = ant.cpp fractal_land.cpp renderer.cpp window.cpp ant_simu_openmp.cpp
OBJECTS = $(addprefix $(OBJDIR)/,$(SOURCES:.cpp=.o))
MPI_OBJECT = $(OBJDIR)/ant_simu_mpi.o

TARGET = $(BINDIR)/ant_simu.exe
MPI_TARGET = $(BINDIR)/ant_simu_mpi.exe

ALL = $(TARGET)

default:	help

all: $(ALL)

clean:
	@rm -fr $(OBJDIR) *~

$(OBJDIR):
	@mkdir -p $(OBJDIR)

$(OBJDIR)/%.o: $(SRCDIR)/%.cpp | $(OBJDIR)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS2) -c $< -o $@

$(TARGET): $(OBJECTS)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS2) $^ -o $@ $(LIB)

$(MPI_OBJECT): $(SRCDIR)/ant_simu_mpi.cpp | $(OBJDIR)
	$(MPICXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@

$(MPI_TARGET): $(filter-out $(OBJDIR)/ant_simu_openmp.o,$(OBJECTS)) $(MPI_OBJECT)
	$(MPICXX) $(CPPFLAGS) $(CXXFLAGS2) $^ -o $@ $(LIB)

help:
	@echo "Available targets : "
	@echo "    all            : compile main executable"
	@echo "    $(MPI_TARGET)  : compile MPI executable"
	@echo "Add DEBUG=yes to compile in debug"
	@echo "Configuration :"
	@echo "    CXX      :    $(CXX)"
	@echo "    CXXFLAGS :    $(CXXFLAGS)"

%.html: %.md
	pandoc -s --toc $< --css=./github-pandoc.css --metadata pagetitle="OS202 - TD1" -o $@
