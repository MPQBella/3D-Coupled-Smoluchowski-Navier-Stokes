# 3D-Coupled-Smoluchowski-Navier-Stokes

**Authors:** Erik Chudzik and Bella Duong

This repository contains a high-performance Fortran implementation of a three-dimensional coupled kinetic-fluid model describing the sedimentation of rod-like particles in a fluid under the influence of gravity. The model combines the Smoluchowski equation for particle orientation dynamics with the incompressible Navier–Stokes equations for fluid flow. 

The particle orientation distribution function $f$ on the unit sphere $\mathbb{S}^2$ is approximated using even-degree spherical harmonics truncated at degree $2N$, yielding a hyperbolic system of $M=(N + 1)(2N + 1)$ moment equations coupled to the fluid velocity field. The solver supports moment truncation orders **$N = 1, \dots, 7$**.

The implementation is based on the Clawpack framework.

---
## File Overview

- `driver.f90`, `claw3ez.f90`, `claw3.f90`:  Main routines for initializing and running the coupled 3D simulation.
- `claw3ez.data`: Defines grid resolution, domain bounds, time-stepping, limiters, and boundary conditions.
- `NavSto/`: Three-dimensional incompressible Navier–Stokes solver, including a projection method for a divergence-free velocity field, a Crank–Nicolson method in time
   and central finite differences in space for the diffusive subproblem, and Riemann solvers for the transport subproblem.
- `Mom/`:   $M$-dimensional moment equation solver, including an implicit trapezoidal method for the drift-diffusion terms, and Riemann solvers for the transport subproblem.
- `Mom/Mat/`: Precomputed matrices, eigenvalues, and eigenvectors for different moment orders (`N=1` to `N=7`) for the Riemann solvers.
- `clawlib/`: Supporting routines based on the Clawpack wave-propagation framework.
- `lapack/`: Bundled linear algebra routines (LAPACK/BLAS) used by the implicit drift-diffusion solver.
- `matlab/`: Bundled VisClaw MATLAB routines for visualization and post-processing.
- `q_init.f90`, `vel_init.f90`: Initialization of the particle moments and fluid velocity field.
- `setprob.f90`: Reads simulation parameters from `setprob.data` and loads the moment eigensystems.
- `setprob.data`: Defines the simulation parameters.

  
## Numerical Methods

The coupled system is solved on a 3D Cartesian grid using:

- **Splitting Method:** Second-order splitting alternating between kinetic drift-diffusion, viscous diffusion, pressure projection, and hyperbolic advection.
- **Wave-Propagation Method:** High-resolution 3D finite-volume wave-propagation algorithm in Clawpack (LeVeque), with normal (`rpn3`), transverse (`rpt3`), and double-transverse (`rptt3`) Riemann solvers.
- **Projection Method:** Projection step enforcing the incompressibility condition $\nabla \cdot \mathbf{u} = 0$ via a 3D FFT Poisson solver (`fourn.f90`).
- **Implicit Source Integration:** Crank–Nicolson time integration for viscous fluid diffusion (via 3D FFT) and kinetic rotational drift-diffusion (using LAPACK `dgesv`).

---

## Requirements

- **Fortran Compiler:** `gfortran` (the required LAPACK/BLAS and Clawpack routines are included in this repository)
- **Visualization:** MATLAB (optional, for the bundled VisClaw plotting scripts)

#### Further information and installation instructions for Clawpack are available at [www.clawpack.org](https://www.clawpack.org/).
---

## Compilation and Execution

### 1. Compile

```bash
make
```

### 2. Configure the Simulation

#### Model & Physical Parameters (`setprob.data`)

Edit [`setprob.data`](setprob.data) to select the moment truncation order, fluid viscosity, rotational diffusion, and buoyancy parameter:

```text
1                N_order (moment truncation order 1 to 7)
1.0d-2           eta (fluid viscosity)
0.1d0            Dr (rotational diffusion)
1.0d0            delta (buoyancy parameter)
```

#### Grid, Time-Stepping & Boundary Parameters (`claw3ez.data`)

Edit [`claw3ez.data`](claw3ez.data) to configure:

- Grid resolution (`mx`, `my`, `mz`) and domain bounds (`xlower`, `xupper`, ...)
- Output times (`nout`, `tfinal`)
- Initial and maximum time step (`dtv(1)`, `dtv(2)`)
- Maximum and desired CFL numbers (`cflv(1)`, `cflv(2)`)
- Numerical method settings (`method(1-5)`), including time stepping, order of accuracy, transverse wave propagation, verbosity, and source term splitting (`method(6)` = `mcapa` and `method(7)` = `maux` are set directly in [`driver.f90`](driver.f90))
- Wave limiters (`mthlim_moment`, `mthlim_navsto`)
- Boundary conditions (`mthbc = 2` for periodic boundaries, required by the 3D FFT)

### 3. Run

```bash
./xclaw
```


### 4. Output and Visualization

The simulation results are written in Clawpack output files (`fort.*`).

To visualize results in MATLAB, add the bundled `matlab/` directory to your path and run `plotclaw3` from the repository root (configured via [`setplot3.m`](setplot3.m) and [`afterframe.m`](afterframe.m)):

```matlab
addpath('matlab');
plotclaw3;
```

---

## References

The mathematical model is based on the work of Helzel and Tzavaras on the sedimentation of rod-like particles in dilute suspensions.

- [Helzel and Tzavaras – Sedimentation of Rod-Like Particles](https://doi.org/10.48550/arXiv.1510.03235)

The hyperbolic part of the system is solved using the wave-propagation method described by LeVeque.

- [LeVeque (2002) – Finite Volume Methods for Hyperbolic Problems](https://www.clawpack.org/fvmhp_materials/)

The numerical solution of the incompressible Navier–Stokes equations is based on the high-resolution method described by Lee.

- [Lee (2010) – A Class of High-Resolution Algorithms for Incompressible Flows](https://doi.org/10.1016/j.compfluid.2010.01.012)

The implementation is based on the Clawpack framework.
- [Clawpack](https://www.clawpack.org/)
