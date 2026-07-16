# CubedSphere_Fortran
A Fortran library to solve the Einstein-matter equations in U(1) symmetry on a torus. 

The code evolves the Einstein equations using the U(1) symmetric orthonormal frame formalism derived in "Turbulence, Norm Inflation, and the Rendall Instability for the Einstein-Euler System with Positive Cosmological Constant" by Elliot Marshall, arXiv:2607.11375. See that paper and the references within for further details.

## Setup
Currently the code is set up to use finite difference and finite volume methods on a square NxN domain 

## To do:

* Setup MPI modules so that the code can run on clusters.
* Remove requirement for a uniform square NxN grid.
* Improve the user interface etc.
* Generalise my 1D AMR code to 2D?
