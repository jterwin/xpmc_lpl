

FC = gfortran
MPIFC = mpifort

SRCDIR = ./src
EXEDIR = ./wrk


ifeq ($(FC),gfortran)

  #FFLAGS = -O2
  FFLAGS = -O3  -fimplicit-none  -Wall 
  #FFLAGS = -O0 -Wall -fcheck=all
  #FFLAGS = -O0 -Wall -fcheck=all -g -fbacktrace -ffpe-trap=denormal
  #FFLAGS = -O0 -Wall -Wextra -Wimplicit-interface -fPIC -fmax-errors=1 -g -fcheck=all -fbacktrace
  #FFLAGS = -O3 -Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace -ffpe-trap=zero,overflow,underflow,denormal  -std=f2008

  FFLAGS += -J$(SRCDIR)

  # add hdf5 support
  LDLIBS = -lhdf5_fortran -lhdf5

  # add include and library paths on Mac (for Macports paths)
  UNAME_S := $(shell uname -s)
  ifeq ($(UNAME_S),Darwin)
    LDINC = -I/opt/local/include
    LDFLAGS = -L/opt/local/lib
  endif

endif
ifeq ($(FC),ifort)

  FFLAGS = -O2
#FLAGS = -Ofast

  FFLAGS += -module $(SRCDIR)

  # add hdf5 support
  LDLIBS = -lhdf5_fortran -lhdf5

  # add include and library paths on HIPAS
  UNAME_N := $(shell uname -n)
  ifeq ($(UNAME_N),hipas.lpl.arizona.edu)
    LDINC = -I/usr/local/include
    LDFLAGS = -L/usr/local/lib
    LDLIBS += -lrt -lz -ldl -lm -Wl,-rpath -Wl,/usr/local/lib
  endif

endif




FFLAGS += -cpp
#FFLAGS += -DONE_BODY


#OBJ = constants.o subs.o ExtFiles.o alea.o params.o regnum.o photo_ionization.o fascis.o
OBJ =  $(addprefix $(SRCDIR)/, alea.o constants.o ExtFiles.o fascis.o params.o photo_ionization.o regnum.o subs.o hdf5_utils.o)


## executables
.PHONY: all clean docs
all: $(addprefix $(EXEDIR)/, xpmc.x)

$(EXEDIR)/xpmc.x: $(OBJ) $(SRCDIR)/main.o
	$(FC) $(FFLAGS) $(LDINC) -o $@ $^ $(LDFLAGS) $(LDLIBS)

$(EXEDIR)/xpmc_mpi.x: $(OBJ) $(SRCDIR)/mpi_main.o
	mpif90 $(FFLAGS) $(LDINC) -o $@ $^ $(LDFLAGS) $(LDLIBS)



## compilation files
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
