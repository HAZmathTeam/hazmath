#####################################################
# Modified 2017-04-03 --jha & xh
# Last Modified 2018-08-30 --ltz1
####################################################
# SRC File name
SRCFILE = solvers
#SRCFILE = test_Schwarz
#SRCFILE = solvers_frac
#SRCFILE = solvers_bsr
#SRCFILE = haz_multigraph_test

# test of the AMD ordering haz_amd() (src/graphs/amd.c); compares with
# the AMD of SuiteSparse only when WITH_SUITESPARSE=1
EXTRA_SRCFILE = amd_test

HEADERS =

INCLUDE =

LIBS =

# Switch between debug or optimized
CFLAGS = -O # -Wall
FFLAGS = -O # -Wall

## If external libraries support is compiled in the hazmath library,
## uncomment  the corresponding line below:
## The default is no SuiteSparse: direct solves use the HAZmath internal
## solver with the AMD ordering. To use SuiteSparse, build hazmath with
## suitesparse=yes and add the line WITH_SUITESPARSE=1 here.
WITH_LAPACK=1

sinclude ../examples.mk
