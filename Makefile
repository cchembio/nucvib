FC = ifort
FFLAG = -O2
LIBS = -qmkl
PREFIX = /home/bschroeder/NucVib
DEBUG = -g -traceback -check all
AR = ar r
RM = rm
INST = $(PREFIX)/bin/
SRCDIR = $(PREFIX)/src/
PROGS = nucinp.x nucvib.x nucfit.x
GITREF = d5ad3ba231f0189fd1632ef0ce3f6464ff0db627

SUBF =  $(SRCDIR)version.f90 \
        $(SRCDIR)tools.f90 \
        $(SRCDIR)nvibterminate.f90 \
        $(SRCDIR)nmode.f90 \
        $(SRCDIR)sampling.f90 \
        $(SRCDIR)fitting.f90 \
        $(SRCDIR)potfu.f90 \
        $(SRCDIR)holes.f90 \
        $(SRCDIR)minimize.f90 \
        $(SRCDIR)shifte.f90

SUBV =  $(SRCDIR)version.f90 \
        $(SRCDIR)conversion.f90 \
        $(SRCDIR)tools.f90 \
        $(SRCDIR)lapack_wrapper.f90 \
        $(SRCDIR)stringupcase.f90 \
        $(SRCDIR)atlab2charge.f90 \
        $(SRCDIR)memory.f90 \
        $(SRCDIR)nvibterminate.f90 \
        $(SRCDIR)diag.f90 \
        $(SRCDIR)vibctrl.f90 \
        $(SRCDIR)potdat.f90 \
        $(SRCDIR)harmdat.f90 \
        $(SRCDIR)fbrdat.f90 \
        $(SRCDIR)grddat.f90 \
        $(SRCDIR)hamdat.f90 \
        $(SRCDIR)eigdat.f90 \
        $(SRCDIR)expdat.f90 \
        $(SRCDIR)dendat.f90 \
        $(SRCDIR)parser.f90 \
        $(SRCDIR)potential.f90 \
        $(SRCDIR)potproc.f90 \
        $(SRCDIR)grid.f90 \
        $(SRCDIR)solver.f90 \
        $(SRCDIR)double_well.f90 \
        $(SRCDIR)eigval.f90 \
        $(SRCDIR)basis.f90 \
        $(SRCDIR)harmonic.f90 \
        $(SRCDIR)autobasis.f90 \
        $(SRCDIR)hermite.f90 \
        $(SRCDIR)fbr.f90 \
        $(SRCDIR)dvr.f90 \
        $(SRCDIR)hamiltonian.f90 \
        $(SRCDIR)expectation.f90 \
        $(SRCDIR)density.f90

OBJ1 = $(SUBF:.f90=.o)
OBJ2 = $(SUBV:.f90=.o)

.PHONY: all clean install uninstall debug versionfile

all: versionfile $(PROGS)

clean:
	@for f in $(PROGS); do rm -f $(INST)/$${f}; done
	rm -f ${SRCDIR}*.o ${SRCDIR}*.mod

install: all
	mkdir -p $(PREFIX)/bin
	cp $(INST)/nucinp.x $(PREFIX)/bin/
	cp $(INST)/nucfit.x $(PREFIX)/bin/
	cp $(INST)/nucvib.x $(PREFIX)/bin/
	cp bin/nucvib $(PREFIX)/bin/

uninstall:
	@echo "Uninstalling NucVib from $(PREFIX)/bin"
	@rm -f $(PREFIX)/bin/nucinp.x
	@rm -f $(PREFIX)/bin/nucfit.x
	@rm -f $(PREFIX)/bin/nucvib.x
	@rm -f $(PREFIX)/bin/nucvib
	@echo "Cleaning object and module files from $(SRCDIR)"
	@rm -f ${SRCDIR}/*.o ${SRCDIR}/*.mod

debug:
	$(MAKE) clean
	$(MAKE) FFLAG="$(DEBUG)"

versionfile:
	@sed -e "s/XXXXXX/$(GITREF)/" $(SRCDIR)version.h > $(SRCDIR)version.f90

nucinp.x: ${SRCDIR}nucinp.o
	$(FC) $(FFLAG) -o ${INST}nucinp.x ${SRCDIR}nucinp.o

nucfit.x: ${OBJ1} ${SRCDIR}nucfit.o
	$(FC) $(FFLAG) -o ${INST}nucfit.x ${SRCDIR}nucfit.o ${OBJ1} ${LIBS}

nucvib.x: ${OBJ2} ${SRCDIR}nucvib.o
	$(FC) $(FFLAG) -o ${INST}nucvib.x ${SRCDIR}nucvib.o ${OBJ2} ${LIBS}

%.o : %.f*
	$(FC) $(FFLAG) -c -module ${SRCDIR} -o $@ $<

