#  Testing the NALP function against explicit formulas for Plm(x)

#What kind of system is this?
SYS := $(shell gcc -dumpmachine)

PROJ = TestNALP

OBJS  = TestNALP.o NALP.o bldtabs.o

FC = gfortran
FFLAGS = -Wall -fdefault-real-8 

.SUFFIXES: .f08

.f08.o:
	$(FC) $(FFLAGS) -c $<

all ${PROJ}:  ${OBJS}
	$(FC) -o ${PROJ} $(FFLAGS) ${OBJS}

clean:
	/bin/rm -f $(PROJ) *.o *~
