#
#               Makefile for the lib code:
#
#       To make an executable, type:            make xclaw
#       (from the application sub-directory)
#
#       To compile a single file.f type:        make file.o
#       (from the application sub-directory)

F90    = gfortran
FFLAGS ?= -O2 -mcmodel=large -fno-pie -I. -IMom

SRC_DIRS = NavSto NavSto/rp Mom Mom/rp clawlib lapack
SRCS     = $(wildcard *.f90) $(foreach d,$(SRC_DIRS),$(wildcard $(d)/*.f $(d)/*.f90))
OBJECTS  = $(patsubst %.f,%.o,$(patsubst %.f90,%.o,$(SRCS)))

all: xclaw

xclaw: $(OBJECTS)
	$(F90) $(FFLAGS) $^ -o $@

%.o: %.f90
	$(F90) -c $(FFLAGS) $< -o $@

%.o: %.f
	$(F90) -c $(FFLAGS) $< -o $@

setprob.o Mom/load_moments.o Mom/src3_mom.o Mom/rp/rpn3_mom.o Mom/rp/rpt3_mom.o Mom/rp/rptt3_mom.o: Mom/moments.i

clean:
	find . \( -name "*.o" -o -name "*.mod" \) -delete
	rm -f xclaw

.PHONY: all clean
