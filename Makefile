FC = ifort
FFLAG = -O0 -g -traceback
AR = ar r
RM = rm
INST = bin/
LIBS = -qmkl=sequential
SRCDIR = src/
PROGS = nucvib.x nucfit.x
#
SUBF =	$(SRCDIR)fitfu.f90 \
       	$(SRCDIR)tools.f90 \
        $(SRCDIR)sfit.f90 \
        $(SRCDIR)nck.f90 \
        $(SRCDIR)minimize.f90 \
        $(SRCDIR)potfu.f90 \
        $(SRCDIR)nmode.f90 \
        $(SRCDIR)holes.f90 \
        $(SRCDIR)shifte.f90
SUBV =	$(SRCDIR)conversion.f90 \
	$(SRCDIR)tools.f90 \
	$(SRCDIR)stringupcase.f90 \
	$(SRCDIR)atlab2charge.f90 \
	$(SRCDIR)nvibterminate.f90 \
        $(SRCDIR)parameters.f90 \
        $(SRCDIR)potential.f90 \
        $(SRCDIR)diag.f90 \
        $(SRCDIR)basis.f90 \
        $(SRCDIR)hermite.f90 \
        $(SRCDIR)matrel.f90 \
        $(SRCDIR)expectation.f90 \
        $(SRCDIR)density.f90
# OBJECT FILES
OBJ1=$(SUBF:.f90=.o)
OBJ2=$(SUBV:.f90=.o)
#
.PHONY:	all
all:	$(PROGS)
#
.PHONY:	clean
clean:	
	for f in $(PROGS) ; do rm $(INST)/$${f} ; done
	rm ${SRCDIR}/*.o
#
nucfit.x: ${OBJ1} ${SRCDIR}nucfit.o 
	$(FC) $(FFLAG) -o ${INST}nucfit.x ${SRCDIR}nucfit.o ${OBJ1} ${LIBS}
#
nucvib.x: ${OBJ2} ${SRCDIR}nucvib.o
	$(FC) $(FFLAG) -o ${INST}nucvib.x ${SRCDIR}nucvib.o ${OBJ2} ${LIBS}
#
%.o : %.f* 
	$(FC) $(FFLAG) -c -module ${SRCDIR} -o $@ $<

