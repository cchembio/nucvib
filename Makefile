FC = ifort
DEBUG = -g -traceback -check all
FFLAG = -O2 
AR = ar r
RM = rm
INST = bin/
LIBS = -qmkl
SRCDIR = src/
PROGS = nucinp.x nucvib.x nucfit.x
GITREF = $(shell git describe --abbrev=40 --always)
#
SUBF =	$(SRCDIR)version.f90 \
	$(SRCDIR)tools.f90 \
	$(SRCDIR)nvibterminate.f90 \
	$(SRCDIR)nmode.f90 \
	$(SRCDIR)sampling.f90 \
	$(SRCDIR)fitting.f90 \
	$(SRCDIR)potfu.f90 \
	$(SRCDIR)holes.f90 \
	$(SRCDIR)minimize.f90 \
        $(SRCDIR)shifte.f90
SUBV =	$(SRCDIR)version.f90 \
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
# OBJECT FILES
OBJ1=$(SUBF:.f90=.o)
OBJ2=$(SUBV:.f90=.o)
#
.PHONY:	all
all:	versionfile $(PROGS)
#
.PHONY:	clean
clean:	
	for f in $(PROGS) ; do rm $(INST)/$${f} ; done
	rm ${SRCDIR}/*.o
#
versionfile:
	@sed -e "s/XXXXXX/$(GITREF)/" $(SRCDIR)version.h > $(SRCDIR)version.f90
#
nucinp.x: ${SRCDIR}nucinp.o 
	$(FC) $(FFLAG) -o ${INST}nucinp.x ${SRCDIR}nucinp.o
#
nucfit.x: ${OBJ1} ${SRCDIR}nucfit.o 
	$(FC) $(FFLAG) -o ${INST}nucfit.x ${SRCDIR}nucfit.o ${OBJ1} ${LIBS}
#
nucvib.x: ${OBJ2} ${SRCDIR}nucvib.o
	$(FC) $(FFLAG) -o ${INST}nucvib.x ${SRCDIR}nucvib.o ${OBJ2} ${LIBS}
#
%.o : %.f* 
	$(FC) $(FFLAG) -c -module ${SRCDIR} -o $@ $<
