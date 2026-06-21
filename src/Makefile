
# src/Makefile — builds MUMPS 5.8.1 static libs and the MUMPS.jl shared wrapper
#
# MUMPS source: ../MUMPS_5.8.1  (sequential, gfortran + OpenMP, PORD only)
# Output:       ../lib/MUMPS    (shared library loaded by Julia via ccall)
#
# Usage:
#   cd src && make          # build everything
#   cd src && make clean    # remove MUMPS build artefacts and ../lib/MUMPS

topdir = ../MUMPS_5.8.1

include $(topdir)/Makefile.inc

# Julia wrapper Fortran sources
SRC = mumps_cmplx_p.f90 mumps_p.f90 call_mumps_cmplx_p.f90 call_mumps_p.f90

# Libraries needed at final link:
#   MUMPS arithmetic libs (d=real, z=complex) + common + PORD
#   LIBSEQ  = $(LAPACK) + dummy libmpiseq  (set in Makefile.inc)
#   LIBBLAS, LIBOTHERS (-lpthread) also from Makefile.inc
LIB = -L$(topdir)/lib -ldmumps -lzmumps -lmumps_common -lpord$(PLAT) \
      -L$(LMETISDIR) -lmetis -lGKlib \
      $(LIBSEQ) $(LIBBLAS) $(LIBOTHERS)

all: $(SRC)
	$(MAKE) -C $(topdir) d z
	$(FL) $(OPTL) $(SHARED_FLAG) -fPIC -fcray-pointer \
	      $(SRC) -o ../lib/MUMPS \
	      -I$(topdir)/include $(LIB)

clean:
	$(MAKE) -C $(topdir) clean
	rm -f ../lib/MUMPS
