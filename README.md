# TODO Makefile anpassen

# 3D-Coupled-Smoluchowski-Navier-Stokes

**Authors:** Erik Chudzik and Bella Duong

This repository contains a Fortran implementation of a three-dimensional coupled kinetic-fluid model describing the sedimentation of rod-like particles in a fluid under the influence of gravity. The model combines the Smoluchowski equation with the incompressible Navier–Stokes equations. The particle orientation distribution is approximated using spherical harmonics, resulting in a system of moment equations.

The implementation is based on the Clawpack framework.

## File Overview

- `driver.f90`, `claw3ez.f90`, `claw3.f90`:  Main routines for initializing and running the coupled 3D simulation.
- `NavSto/`: Three-dimensional incompressible Navier–Stokes solver, including projection method, diffusion, and Riemann solvers.
- `Mom/`: Moment equations for the particle orientation distribution, source terms, and Riemann solvers.
- `Mom/Mat/`: Precomputed matrices, eigenvalues, and eigenvectors for different moment orders (`N=1` to `N=7`).
- `clawlib/`: Supporting routines based on the Clawpack wave-propagation framework.
- `matlab/`: MATLAB routines for visualization and post-processing.
- `q_init.f90`: Initialization of the particle moments.
- `vel_init.f90`: Initialization of the fluid velocity.
- `setprob.f90`: Reads eigenvalues, eigenvector matrices, and simulation parameters.
- `setprob.data`: Defines the simulation parameters.


## Numerical Methods

The coupled system is solved numerically using the following methods:

- **Strang splitting:** Combination of the different numerical steps.
- **Finite volume method:** Spatial discretization of the transport equations.
- **Wave-propagation method:** Numerical solution of the hyperbolic transport terms.
- **Riemann solvers:** Computation of wave speeds and wave propagation in three spatial directions.
- **Crank–Nicolson method:** Time discretization of the diffusion terms.
- **Projection method:** Enforcement of the incompressibility condition.


## Requirements

The following software is required:

- Fortran compiler (e.g. `gfortran`)
- LAPACK libraries
- Make

## Compilation and Execution

Compile the program using:

```bash
make clean
make xclaw
```

Run the simulation using:

```bash
./xclaw
```

## Output

The simulation results are written in Clawpack output files (`fort.*`).

MATLAB scripts can be used to visualize the particle distribution and fluid velocity field.



## References

The mathematical model is based on the work of Helzel and Tzavaras on the sedimentation of rod-like particles in dilute suspensions.

- [Helzel and Tzavaras – Sedimentation of Rod-Like Particles](https://doi.org/10.48550/arXiv.1510.03235)

The hyperbolic part of the system is solved using the wave-propagation method described by LeVeque.

- [LeVeque (2002) – Finite Volume Methods for Hyperbolic Problems](https://www.clawpack.org/fvmhp_materials/)

The numerical solution of the incompressible Navier–Stokes equations is based on the high-resolution method described by Lee.

- [Lee (2010) – A Class of High-Resolution Algorithms for Incompressible Flows](https://doi.org/10.1016/j.compfluid.2010.01.012)

The implementation is based on the Clawpack framework.
- [Clawpack wave-propagation framework](https://www.clawpack.org/).


