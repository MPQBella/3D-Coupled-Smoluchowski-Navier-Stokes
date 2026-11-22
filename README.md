# 3D-Coupled-Smoluchowski-Navier-Stokes

**Authors:** Erik Chudzik and Bella Duong

This repository contains a high-performance Fortran implementation of a three-dimensional coupled kinetic-fluid model describing the sedimentation of rod-like particles in a fluid under the influence of gravity. The model combines the Smoluchowski equation for particle orientation dynamics with the incompressible Navier–Stokes equations for fluid flow. 

The particle orientation distribution function $\psi(\mathbf{x}, \mathbf{m}, t)$ on the unit sphere $\mathbb{S}^2$ is approximated using spherical harmonics truncated at degree $2N$, yielding a hyperbolic system of $\text{meqn}(N) = (N + 1)(2N + 1)$ moment equations coupled to the fluid velocity field. The solver supports moment truncation orders **$N = 1, \dots, 7$** at runtime without recompilation.

For a detailed file-by-file and mathematical walkthrough, see [CODE_OVERVIEW.md](CODE_OVERVIEW.md).

---

## Numerical Methods

The coupled system is solved on a 3D Cartesian grid using:

- **Strang Operator Splitting:** Second-order splitting alternating between kinetic drift-diffusion, viscous diffusion, pressure projection, and hyperbolic advection.
- **Wave-Propagation Method:** High-resolution 3D finite-volume wave-propagation scheme based on Clawpack (LeVeque), with normal (`rpn3`), transverse (`rpt3`), and double-transverse (`rptt3`) Riemann solvers.
- **Projection Method:** Fractional-step projection enforcing the incompressibility condition $\nabla \cdot \mathbf{u} = 0$ via a 3D FFT Poisson solver (`fourn.f90`).
- **Implicit Source Integration:** Crank–Nicolson time integration for viscous fluid diffusion (via 3D FFT) and kinetic rotational drift-diffusion (via LAPACK `dgesv`).

---

## Requirements

- **Fortran Compiler:** `gfortran` (GCC 9 or newer recommended)
- **Linear Algebra Libraries:** LAPACK and BLAS (`liblapack`, `libblas`)
- **Build Tool:** GNU `make`
- **Visualization (optional):** MATLAB (for the bundled Clawpack plotting scripts)

---

## Compilation and Execution

### 1. Compile

```bash
make clean
make -j4
```

This builds the executable `xclaw` with all eigensystem loaders and drift-diffusion matrices ($N = 1, \dots, 7$) linked in, automatically detecting system LAPACK/BLAS flags.

### 2. Configure the Simulation

#### Moment Order & Viscosity (`setprob.data`)

Edit [`setprob.data`](setprob.data) to select the moment truncation order $N \in \{1, \dots, 7\}$ and fluid viscosity $\eta$ (**no recompilation required**):

```text
1                N_order (moment truncation order 1 to 7)
1.0d-2           eta (viscosity)
```

| Order $N$ | Moments ($\text{meqn}$) | Spherical Harmonics Degree | Eigensystem Data | Drift-Diffusion Routine |
| :---: | :---: | :---: | :--- | :--- |
| **1** | 6 | $l \le 2$ | `Mom/Mat/N=1/` | `matrix_N1_drift_diffusion` |
| **2** | 15 | $l \le 4$ | `Mom/Mat/N=2/` | `defineAllgMatrixN2_driftdiffusion` |
| **3** | 28 | $l \le 6$ | `Mom/Mat/N=3/` | `defineAllgMatrixN3_driftdiffusion` |
| **4** | 45 | $l \le 8$ | `Mom/Mat/N=4/` | `defineAllgMatrixN4_driftdiffusion` |
| **5** | 66 | $l \le 10$ | `Mom/Mat/N=5/` | `defineAllgMatrixN5_driftdiffusion` |
| **6** | 91 | $l \le 12$ | `Mom/Mat/N=6/` | `defineAllgMatrixN6_driftdiffusion` |
| **7** | 120 | $l \le 14$ | `Mom/Mat/N=7/` | `defineAllgMatrixN7_driftdiffusion` |

At runtime, `driver.f90` dynamically allocates memory for $\text{meqn}(N)$, `load_moments.f90` loads the 9 eigensystem files from `Mom/Mat/N=<N>/`, `claw3ez.f90` broadcasts `mthlim_moment` to all $\text{meqn}$ waves, and `matrix_drift_diffusion.f90` dispatches to the corresponding drift-diffusion routine.

#### Grid, Time-Stepping & Boundary Parameters (`claw3ez.data`)

Edit [`claw3ez.data`](claw3ez.data) to configure:
- Grid resolution `mx`, `my`, `mz` (**must be powers of 2** for the 3D FFT, e.g., `32`, `64`, `128`)
- Domain bounds, output times (`nout`, `tfinal`), CFL limits, and wave limiters (`mthlim_moment`, `mthlim_navsto`)
- Boundary conditions (`mthbc = 2` for periodic boundaries, required by the 3D FFT)

Initial conditions can be customized in [`q_init.f90`](q_init.f90) and [`vel_init.f90`](vel_init.f90); rotational diffusion (`Dr`) and buoyancy coupling (`delta`) are set in [`Mom/src3_mom.f90`](Mom/src3_mom.f90) and [`NavSto/src3_navsto.f90`](NavSto/src3_navsto.f90).

### 3. Run

```bash
./xclaw
```

### 4. Output and Visualization

The solver writes standard Clawpack ASCII output frames in the working directory:
- `fort.qXXXX` — Cell-averaged particle moments
- `fort.vXXXX` — Cell-averaged fluid velocity components $(u, v, w)$
- `fort.tXXXX` — Frame timestamps and grid metadata
- `fort.info` — Time-stepping diagnostics (`dt`, CFL, step counts)

To visualize results in MATLAB, add `matlab/` to your path and run `plotclaw3` from the repository root (configured via [`setplot3.m`](setplot3.m) and [`afterframe.m`](afterframe.m)):

```matlab
addpath('matlab');
plotclaw3;
```

---

## Repository Structure

```text
3D-Coupled-Smoluchowski-Navier-Stokes/
├── driver.f90                # Entry point and dynamic workspace allocation
├── claw3ez.f90               # Parameter I/O and simulation driver
├── claw3.f90                 # Main time-stepping loop (Strang splitting)
├── setprob.f90               # Reads setprob.data and loads moment eigensystems
├── q_init.f90                # Initial conditions for particle moments
├── vel_init.f90              # Initial conditions for fluid velocity
├── setprob.data              # Moment order N (1–7) and viscosity eta
├── claw3ez.data              # Grid, domain, time-stepping, limiter, and BC settings
├── Makefile                  # Build system with automatic LAPACK/BLAS detection
├── Mom/                      # Smoluchowski moment equations
│   ├── moments.i             # Shared eigensystem storage (up to 120 moments)
│   ├── load_moments.f90      # Runtime eigensystem loader (N = 1..7)
│   ├── src3_mom.f90          # Implicit Crank–Nicolson drift-diffusion step
│   ├── matrix_drift_diffusion.f90         # Dispatcher for N = 1..7
│   ├── matrix_N1_drift_diffusion.f90      # Drift-diffusion matrix (N = 1)
│   ├── defineAllgMatrixN*_driftdiffusion.f # Drift-diffusion matrices (N = 2..7)
│   ├── Mat/N=1..7/           # Precomputed eigenvector/eigenvalue matrices
│   └── rp/                   # Moment Riemann solvers (rpn3, rpt3, rptt3)
├── NavSto/                   # 3D incompressible Navier–Stokes solver
│   ├── navsto.f90            # Navier–Stokes Strang-splitting step
│   ├── projection.f90        # FFT-based pressure projection
│   ├── div_free_cell_ave.f90 # Divergence-free cell-average velocity update
│   ├── fourn.f90             # 3D Fast Fourier Transform
│   ├── src3_navsto.f90       # Viscous diffusion and buoyancy source step
│   └── rp/                   # Navier–Stokes Riemann solvers
├── clawlib/                  # Core 3D Clawpack wave-propagation routines
├── setplot3.m                # MATLAB 3D plotting configuration
├── afterframe.m              # MATLAB post-frame hook
└── matlab/                   # Bundled Clawpack MATLAB visualization library
```

---

## References

1. **Helzel, C. and Tzavaras, A. E.** — *A kinetic-fluid model for the sedimentation of rod-like particles in dilute suspensions*. [arXiv:1510.03235](https://doi.org/10.48550/arXiv.1510.03235).
2. **LeVeque, R. J. (2002)** — *Finite Volume Methods for Hyperbolic Problems*. Cambridge University Press. [clawpack.org](https://www.clawpack.org/).
3. **Lee, L. (2010)** — *A class of high-resolution algorithms for incompressible flows on Cartesian grids*. Computers & Fluids, 39(8), 1332–1347.
