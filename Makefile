#
#               Makefile for the lib code:
#
#       To make an executable, type:            make xclaw
#       (from the application sub-directory)
#
#       To compile a single file.f type:        make file.o
#       (from the application sub-directory)

CLAW ?= /$PATH$/$TO$/$THIS$/$FOLDER$

FFLAGS ?= -O2 -mcmodel=large -fno-pie -I. -IMom
LFLAGS = $(FFLAGS)
F77 = gfortran -c
LINK = gfortran -mcmodel=large
F90 = gfortran

# Default target when typing just 'make'
default: xclaw
all: xclaw

%.o: %.f90
	$(F90) -c $(FFLAGS) $< -o $@

%.o: %.f
	$(F90) -c $(FFLAGS) $< -o $@

OBJECTS = \
  driver.o \
  q_init.o \
  vel_init.o \
  setprob.o \
  claw3ez.o \
  claw3.o \
  ./clawlib/bc3.o \
  ./clawlib/out3.o \
  ./clawlib/step3.o \
  ./clawlib/flux3.o \
  ./clawlib/copy3.o \
  ./clawlib/limiter.o \
  ./clawlib/philim.o \
  ./clawlib/chkmth.o \
  ./clawlib/dimsp3.o \
  ./clawlib/step3ds.o \
  ./NavSto/div_free_cell_ave.o \
  ./NavSto/fourn.o \
  ./NavSto/navsto.o \
  ./NavSto/projection.o \
  ./NavSto/src3_navsto.o \
  ./NavSto/rp/rpn3_navsto.o \
  ./NavSto/rp/rpt3_navsto.o \
  ./NavSto/rp/rptt3_navsto.o \
  ./Mom/load_moments.o \
  ./Mom/matrix_N1_drift_diffusion.o \
  ./Mom/defineAllgMatrixN2_driftdiffusion.o \
  ./Mom/defineAllgMatrixN3_driftdiffusion.o \
  ./Mom/defineAllgMatrixN4_driftdiffusion.o \
  ./Mom/defineAllgMatrixN5_driftdiffusion.o \
  ./Mom/defineAllgMatrixN6_driftdiffusion.o \
  ./Mom/defineAllgMatrixN7_driftdiffusion.o \
  ./Mom/matrix_drift_diffusion.o \
  ./Mom/src3_mom.o \
  ./Mom/rp/rpn3_mom.o \
  ./Mom/rp/rpt3_mom.o \
  ./Mom/rp/rptt3_mom.o

# Dependencies on include files
./Mom/load_moments.o: ./Mom/load_moments.f90 ./Mom/moments.i
setprob.o: setprob.f90 ./Mom/moments.i
./Mom/src3_mom.o: ./Mom/src3_mom.f90 ./Mom/moments.i
./Mom/rp/rpn3_mom.o: ./Mom/rp/rpn3_mom.f90 ./Mom/moments.i
./Mom/rp/rpt3_mom.o: ./Mom/rp/rpt3_mom.f90 ./Mom/moments.i
./Mom/rp/rptt3_mom.o: ./Mom/rp/rptt3_mom.f90 ./Mom/moments.i

objects: $(OBJECTS)

# Autodetect LAPACK flags (-llapack if available, else fallback to versioned library)
ifeq ($(shell ld -llapack -o /dev/null 2>&1 | grep -c "cannot find"),0)
  LAPACK ?= -llapack -lblas
else
  LAPACK ?= -l:liblapack.so.3 -l:libblas.so.3
endif

xclaw: $(OBJECTS)
	$(LINK) $(LFLAGS) $(OBJECTS) $(LAPACK) -o xclaw

clean:
	find . -name "*.o" -delete
	find . -name "*.mod" -delete
	rm -f xclaw

.PHONY: all default clean objects
