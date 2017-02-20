# target = gnu intel mpi_gnu mpi_intel
#

## executables
.PHONY: gnu mpi_gnu intel mpi_intel clean docs


#
SRCDIR = ./src
EXEDIR = ./wrk
EXE = $(EXEDIR)/xpmc.x

all: gnu
#ifeq ( ,$(MAKECMDGOALS))
#  MAKECMDGOALS = gnu
#endif

# gnu flags
ifeq (gnu,$(findstring gnu,$(MAKECMDGOALS)))
  FC = gfortran

  FFLAGS = -O3 -fimplicit-none
  #gnu mpi_gnu: FFLAGS = -O3 -fimplicit-none
  #gnu mpi_gnu: FFLAGS = -O0 -Wall -fcheck=all
  #gnu mpi_gnu: FFLAGS = -O0 -Wall -Wextra -Wimplicit-interface -fPIC -fmax-errors=1 -g -fcheck=all -fbacktrace
  #gnu mpi_gnu: FFLAGS = -O3 -Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace -ffpe-trap=zero,overflow,underflow,denormal  -std=f2008

  FFLAGS += -J$(SRCDIR)
endif

# intel flags
ifeq (intel,$(findstring intel,$(MAKECMDGOALS)))

  FC = ifort

  FFLAGS = -O2
  #intel: FLAGS = -Ofast

  FFLAGS += -module $(SRCDIR)
endif

FFLAGS += -cpp
#FFLAGS += -DONE_BODY


# add hdf5 support
LDLIBS = -lhdf5_fortran -lhdf5
#LDLIBS = -l:libhdf5_fortran.a -l:libhdf5.a

# add include and library paths on Mac (for Macports paths)
UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
  LDINC = -I/opt/local/include
  LDFLAGS = -L/opt/local/lib
endif

# add include and library paths on HIPAS
UNAME_N := $(shell uname -n)
ifeq ($(UNAME_N),hipas.lpl.arizona.edu)
  LDINC = -I/usr/local/include
  LDFLAGS = -L/usr/local/lib
  LDLIBS += -lrt -lz -ldl -lm -Wl,-rpath -Wl,/usr/local/lib
endif


# mpi compiler
MAINO = main.o
ifeq (mpi,$(findstring mpi,$(MAKECMDGOALS)))
  FC = mpif90
  MAINO = mpi_main.o

  #FFLAGS += -DHDF_MPI

#  FC = gfortran
#  FFLAGS +=  -Wl,-flat_namespace # -Wl,-commons,use_dylibs
#  LDINC += -I/opt/local/include/openmpi-gcc49 -I/opt/local/lib/openmpi-gcc49
#  LDFLAGS += -L/opt/local/lib/openmpi-gcc49
#  LDLIBS += -lmpi_usempif08 -lmpi_usempi_ignore_tkr -lmpi_mpifh -lmpi
endif


# compiled objects
OBJ = $(addprefix $(SRCDIR)/, alea.o constants.o ExtFiles.o fascis.o params.o photo_ionization.o regnum.o subs.o hdf5_utils.o $(MAINO))


gnu intel mpi_gnu mpi_intel: $(EXE)

$(EXE): $(OBJ)
	$(FC) $(FFLAGS) $(LDINC) -o $(EXE) $^ $(LDFLAGS) $(LDLIBS)


$(SRCDIR)/alea.o: $(addprefix $(SRCDIR)/, constants.o)
$(SRCDIR)/ExtFiles.o: $(addprefix $(SRCDIR)/, constants.o subs.o)
$(SRCDIR)/fascis.o: $(addprefix $(SRCDIR)/, alea.o constants.o params.o subs.o)
$(SRCDIR)/hdf5_utils.o: $(addprefix $(SRCDIR)/, constants.o)
$(SRCDIR)/params.o: $(addprefix $(SRCDIR)/, constants.o)
$(SRCDIR)/photo_ionization.o: $(addprefix $(SRCDIR)/, constants.o ExtFiles.o params.o regnum.o subs.o)
$(SRCDIR)/regnum.o: $(addprefix $(SRCDIR)/, constants.o ExtFiles.o params.o subs.o hdf5_utils.o)
$(SRCDIR)/subs.o: $(addprefix $(SRCDIR)/, constants.o)
$(SRCDIR)/main.o: $(addprefix $(SRCDIR)/, constants.o params.o alea.o regnum.o photo_ionization.o hdf5_utils.o)
$(SRCDIR)/mpi_main.o: $(addprefix $(SRCDIR)/, constants.o params.o alea.o regnum.o photo_ionization.o hdf5_utils.o)

%.o : %.f90
	$(FC) $(FFLAGS) $(LDINC) -c -o $@ $<



docs:
	cd docs; doxygen exop.doxy

clean:
	rm -f $(SRCDIR)/*.o
	rm -f $(SRCDIR)/*.mod 
	rm -f $(EXEDIR)/*.x
