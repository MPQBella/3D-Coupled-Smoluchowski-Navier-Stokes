#
#               Makefile for the lib code:
#
#       To make an executable, type:            make xclaw
#       (from the application sub-directory)
#
#       To compile a single file.f type:          make file.o
#       (from the application sub-directory)
#
#       To compile the lib library files type:    make claw2
#       (from the claw/clawpack/2d/lib sub-directory)
#
#       To combine all source files type:         make program
#       (from the application sub-directory)
#       (sometimes easier to debug all in one)

CLAW ?= /gpfs/project/myduo100/claw


FFLAGS ?= -O2 -mcmodel=large -fno-pie 
LFLAGS = $(FFLAGS)
F77 = gfortran -c
LINK = gfortran -no-pie -mcmodel=large
F90 = gfortran

%.o: %.f90
	$(F90) -c $(FFLAGS) $< -o $@
	
OBJECTS = \
  driver.o \
  q_init.o \
  vel_init.o \
  setprob.o \
  setaux.o \
  claw3ez.o \
  claw3.o \
  ./clawlib/bc3.o \
  ./clawlib/out3.o \
  ./clawlib/step3.o \
  ./clawlib/flux3.o \
  ./clawlib/copy3.o \
  ./clawlib/limiter.o \
  ./clawlib/b4step3.o \
  ./clawlib/philim.o \
  ./clawlib/restart3.o \
  ./clawlib/chkmth.o \
  ./clawlib/dimsp3.o \
  ./clawlib/step3ds.o\
  ./NavSto/div_free_cell_ave.o \
  ./NavSto/fourn.o \
  ./NavSto/navsto.o \
  ./NavSto/projection.o \
  ./NavSto/src3_navsto.o \
  ./NavSto/rp/rpn3_navsto.o \
  ./NavSto/rp/rpt3_navsto.o \
  ./NavSto/rp/rptt3_navsto.o \
  ./Mom/matrix_N1_drift_diffusion.o \
  ./Mom/src3_mom.o \
  ./Mom/rp/rpn3_mom.o \
  ./Mom/rp/rpt3_mom.o \
  ./Mom/rp/rptt3_mom.o 
  
LAPACK = -llapack -lblas

xclaw: $(OBJECTS)
	$(LINK) $(LFLAGS) $(OBJECTS) $(LAPACK) -o xclaw

%.o: %.f
	$(F90) -c $(FFLAGS) $< -o $@

clean:
	find . -name "*.o" -delete
	rm -f xclaw

.PHONY: clean
