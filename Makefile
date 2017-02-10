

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

endif
ifeq ($(FC),ifort)

  FFLAGS = -O2
#FLAGS = -Ofast

  FFLAGS += -module $(SRCDIR)

endif




UNAME_S := $(shell uname -s)

ifeq ($(UNAME_S),Darwin)
  LDINC = -I/opt/local/include
  LDLIB = -L/opt/local/lib
endif
LDFLAGS = -lhdf5 -lhdf5_fortran


FFLAGS += -cpp
#FFLAGS += -DONE_BODY


#OBJ = constants.o subs.o ExtFiles.o alea.o params.o regnum.o photo_ionization.o fascis.o
OBJ =  $(addprefix $(SRCDIR)/, alea.o constants.o ExtFiles.o fascis.o params.o photo_ionization.o regnum.o subs.o hdf5_utils.o)


## executables
.PHONY: all clean docs
all: $(addprefix $(EXEDIR)/, xpmc.x)

$(EXEDIR)/xpmc.x: $(OBJ) $(SRCDIR)/main.f90
	$(FC) $(FFLAGS) $(LDINC) $(LDLIB) $(OBJ) $(SRCDIR)/main.f90 $(LDFLAGS) -o $(EXEDIR)/xpmc.x

$(EXEDIR)/xpmc_mpi.x: $(OBJ) $(SRCDIR)/mpi_main.f90
	mpif90 $(FFLAGS) $(LDINC) $(LDLIB) $(OBJ) $(SRCDIR)/mpi_main.f90 $(LDFLAGS) -o $(EXEDIR)/xpmc_mpi.x



## compilation files
$(SRCDIR)/alea.o: $(addprefix $(SRCDIR)/, constants.o)
$(SRCDIR)/ExtFiles.o: $(addprefix $(SRCDIR)/, constants.o subs.o)
$(SRCDIR)/fascis.o: $(addprefix $(SRCDIR)/, alea.o constants.o params.o subs.o)
$(SRCDIR)/hdf5_utils.o: $(addprefix $(SRCDIR)/, constants.o)
$(SRCDIR)/params.o: $(addprefix $(SRCDIR)/, constants.o)
$(SRCDIR)/photo_ionization.o: $(addprefix $(SRCDIR)/, constants.o ExtFiles.o params.o regnum.o subs.o)
$(SRCDIR)/regnum.o: $(addprefix $(SRCDIR)/, constants.o ExtFiles.o params.o subs.o hdf5_utils.o)
$(SRCDIR)/subs.o: $(addprefix $(SRCDIR)/, constants.o)

%.o : %.f90
	$(FC) $(FFLAGS) $(LDINC) -c -o $@ $<



docs:
	cd docs; doxygen exop.doxy

clean:
	rm -f $(SRCDIR)/*.o
	rm -f $(SRCDIR)/*.mod 
	rm -f $(EXEDIR)/*.x
