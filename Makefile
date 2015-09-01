

FC = mpif90
FLAGS = -O2

#FC = ifort
#FLAGS = -Ofast

OBJ = constants.o subs.o ExtFiles.o alea.o params.o domus.o photo_ionization.o fascis.o


## executables
all: mpi_xph.x

xp.mc: $(OBJ) main.f90
	$(FC) $(FLAGS) $(OBJ) main.f90 -o xp.mc

mpi_xph.x: $(OBJ) mpi_main.f90
	mpif90 $(FLAGS) $(OBJ) mpi_main.f90 -o mpi_xph.x



## compilation files
fascis.o: fascis.f90 alea.f90 params.f90
	$(FC) $(FLAGS) -c fascis.f90 -o fascis.o

domus.o: domus.f90 params.f90
	$(FC) $(FLAGS) -c domus.f90 -o domus.o

%.o : %.f*
	$(FC) $(FLAGS) -c -o $@ $<

clean:
	rm -f *.o
	rm -f *.mod 
	rm -f xp.mc
