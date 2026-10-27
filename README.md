# 3D-Coupled-Smoluchowski-Navier-Stokes

**Authors:** Bella Duong and Erik Chudzik

This project was developed in collaboration with Erik Chudzik.

This repository contains a Fortran implementation of a three-dimensional coupled kinetic-fluid model describing the sedimentation of rod-like particles in a fluid under the influence of gravity. The model combines the Smoluchowski equation with the incompressible Navier–Stokes equations.

The implementation is based on the Clawpack framework.

## File Overview

- `driver.f90`, `claw3ez.f90`, `claw3.f90`: Main program, input handling, and coupled time integration.
- `NavSto/`: Three-dimensional incompressible Navier–Stokes solver, including pressure projection, diffusion, and Riemann solvers.
- `Mom/`: Moment equations for the particle orientation distribution, source terms, Riemann solvers, and associated matrices.
- `clawlib/`: Supporting routines based on the Clawpack wave-propagation framework.
- `q_init.f90`: Initialization of the particle moments.
- `vel_init.f90`: Initialization of the fluid velocity.
- `setprob.f90`: Reading and initialization of problem-specific parameters.
- `claw3ez.data`: Computational domain, grid resolution, and time-stepping parameters.
- `setprob.data`: Physical and numerical parameters.
- `matlab/`: MATLAB routines for visualization and post-processing.
- `docs/`: Additional documentation of the mathematical model, numerical methods, program structure, and usage.


