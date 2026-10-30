# 3D-Coupled-Smoluchowski-Navier-Stokes

**Authors:** Bella Duong and Erik Chudzik

This repository contains a Fortran implementation of a three-dimensional coupled kinetic-fluid model describing the sedimentation of rod-like particles in a fluid under the influence of gravity. The model combines the Smoluchowski equation with the incompressible Navier–Stokes equations. The particle orientation distribution is approximated using spherical harmonics, resulting in a system of moment equations.

The implementation is based on the Clawpack framework.

## File Overview

- `driver.f90`, `claw3ez.f90`, `claw3.f90`:  Main routines for initializing and running the coupled 3D simulation.
- `NavSto/`: Three-dimensional incompressible Navier–Stokes solver, including pressure projection, diffusion, and Riemann solvers.
- `Mom/`: Moment equations for the particle orientation distribution, source terms, Riemann solvers, and associated matrices.
- `clawlib/`: Supporting routines based on the Clawpack wave-propagation framework.
- `q_init.f90`: Initialization of the particle moments.
- `vel_init.f90`: Initialization of the fluid velocity.
- `setprob.f90`: Reads eigenvalues, eigenvector matrices, and simulation parameters.
- `setprob.data`: Defines the simulation parameters.
- `matlab/`: MATLAB routines for visualization and post-processing.
- `docs/`: Additional documentation of the mathematical model, numerical methods, program structure, and usage.

## Numerical Methods

The coupled system is solved numerically using the following methods:

- **Finite volume method:** Spatial discretization of the transport equations.
- **Wave-propagation method:** Numerical solution of the hyperbolic transport terms.
- **Riemann solvers:** Computation of wave speeds and wave propagation in three spatial directions.
- **Crank–Nicolson method:** Time discretization of the diffusion terms.
- **Projection method:** Enforcement of the incompressibility condition.
- **Strang splitting:** Combination of the different numerical steps.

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

The numerical implementation uses the Clawpack wave-propagation framework.


## Further Documentation

More detailed information about the mathematical model, numerical methods, and code structure can be found in the `docs/` directory.

