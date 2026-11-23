# Todo Makefile anpassen

# 3D-Coupled-Smoluchowski-Navier-Stokes

**Authors:** Erik Chudzik and Bella Duong

This repository contains a high-performance Fortran implementation of a three-dimensional coupled kinetic-fluid model describing the sedimentation of rod-like particles in a fluid under the influence of gravity. The model combines the Smoluchowski equation for particle orientation dynamics with the incompressible Navier–Stokes equations for fluid flow. 

The particle orientation distribution function $\psi(\mathbf{x}, \mathbf{m}, t)$ on the unit sphere $\mathbb{S}^2$ is approximated using spherical harmonics truncated at degree $2N$, yielding a hyperbolic system of $\text{meqn}(N) = (N + 1)(2N + 1)$ moment equations coupled to the fluid velocity field. The solver supports moment truncation orders **$N = 1, \dots, 7$** at runtime without recompilation.

The implementation is based on the Clawpack framework.

---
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

The coupled system is solved on a 3D Cartesian grid using:

- **Strang Operator Splitting:** Second-order splitting alternating between kinetic drift-diffusion, viscous diffusion, pressure projection, and hyperbolic advection.
- **Wave-Propagation Method:** High-resolution 3D finite-volume wave-propagation scheme based on Clawpack (LeVeque), with normal (`rpn3`), transverse (`rpt3`), and double-transverse (`rptt3`) Riemann solvers.
- **Projection Method:** Fractional-step projection enforcing the incompressibility condition $\nabla \cdot \mathbf{u} = 0$ via a 3D FFT Poisson solver (`fourn.f90`).
- **Implicit Source Integration:** Crank–Nicolson time integration for viscous fluid diffusion (via 3D FFT) and kinetic rotational drift-diffusion (via LAPACK `dgesv`).

---

## Requirements

- **Fortran Compiler:** `gfortran` 
- **Linear Algebra Libraries:** LAPACK
- **Visualization:** MATLAB (for the bundled Clawpack plotting scripts)

---

## Compilation and Execution

### 1. Compile

```bash
make
```

### 2. Configure the Simulation

#### Moment Order & Viscosity (`setprob.data`)

Edit [`setprob.data`](setprob.data) to select the moment truncation order $N \in \{1, \dots, 7\}$ and fluid viscosity $\eta$:

```text
1                N_order (moment truncation order 1 to 7)
1.0d-2           eta (viscosity)
```

At runtime, `driver.f90` dynamically allocates memory for $\text{meqn}(N)$, `load_moments.f90` loads the 9 eigensystem files from `Mom/Mat/N=<N>/`, `claw3ez.f90` broadcasts `mthlim_moment` to all $\text{meqn}$ waves, and `matrix_drift_diffusion.f90` dispatches to the corresponding drift-diffusion routine.

#### Grid, Time-Stepping & Boundary Parameters (`claw3ez.data`)

Edit [`claw3ez.data`](claw3ez.data) to configure:
- Grid resolution `mx`, `my`, `mz` 
- Domain bounds, output times (`nout`, `tfinal`), CFL limits, and wave limiters (`mthlim_moment`, `mthlim_navsto`)
- Boundary conditions (`mthbc = 2` for periodic boundaries, required by the 3D FFT)

Initial conditions can be customized in [`q_init.f90`](q_init.f90) and [`vel_init.f90`](vel_init.f90); rotational diffusion (`Dr`) and buoyancy coupling (`delta`) are set in [`Mom/src3_mom.f90`](Mom/src3_mom.f90) and [`NavSto/src3_navsto.f90`](NavSto/src3_navsto.f90).

### 3. Run

```bash
./xclaw
```

### 4. Output and Visualization

The simulation results are written in Clawpack output files (`fort.*`).

To visualize results in MATLAB, add `matlab/` to your path and run `plotclaw3` from the repository root (configured via [`setplot3.m`](setplot3.m) and [`afterframe.m`](afterframe.m)):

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
- [Clawpack wave-propagation framework](https://www.clawpack.org/).
