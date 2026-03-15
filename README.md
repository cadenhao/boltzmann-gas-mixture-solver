# Asymptotic-Preserving Scheme for Boltzmann Gas Mixtures with Disparate Mass

MATLAB implementation of numerical solvers for the homogeneous Boltzmann equation describing binary gas mixtures under the disparate-mass scaling. This codebase accompanies the paper:

> **An efficient Asymptotic-Preserving scheme for the Boltzmann mixture with disparate mass**
> Z. Hao, N. Jiang, and L. Liu
> *Submitted to SIAM Journal on Scientific Computing*

## Overview

When two gas species have vastly different molecular masses (e.g. electrons and ions in a plasma, with mass ratios of 10^2 to 10^5), their velocity distributions evolve on widely separated time scales. This **epochal relaxation** phenomenon was first identified by Grad (1960s) and rigorously characterized by Degond and Lucquin-Desreux, who showed three distinct relaxation stages:

1. **Fast scale** (tau = 1) -- the light species thermalizes via self-collisions while the heavy species remains nearly stationary.
2. **Intermediate scale** (tau = epsilon) -- the heavy species begins to relax via self-collisions; the light species has reached a centered Maxwellian equilibrium.
3. **Slow scale** (tau = epsilon^2) -- both species are thermalized; their temperatures relax toward each other via a macroscopic ODE system.

Here epsilon = sqrt(m_L / m_H) is the square root of the mass ratio.

Standard Fourier spectral methods require a velocity grid resolution of O(1/epsilon^{2d}) to resolve the disparate thermal velocities, making direct computation infeasible for small epsilon. This project implements two approaches for evaluating the inter-particle collision operators, and compares them:

### Asymptotic-Expansion (AE) Method

The **AE method** approximates the inter-particle collision operators via truncated asymptotic expansions in epsilon:

```
Q^{LH}_epsilon ≈ sqrt(1+epsilon^2) * (Q^{LH}_0 + epsilon * Q^{LH}_1 + epsilon^2 * Q^{LH}_2)
Q^{HL}_epsilon ≈ sqrt(1+epsilon^2) * (Q^{HL}_0 + epsilon * Q^{HL}_1)
```

Each term reduces to velocity-space integrals and derivatives that can be evaluated on a single uniform grid (no epsilon-dependent resolution), achieving **O(N_v^d) complexity independent of epsilon**. The key algorithmic innovation is a **dual-grid procedure**:

1. **Cartesian grid** -- used by the Fourier spectral method for intra-particle collision operators (Q^{LL}, Q^{HH}).
2. **Polar grid** -- constructed to efficiently evaluate the angular integrals appearing in the asymptotic light-heavy operators (Q^{LH}_0, Q^{LH}_1, Q^{LH}_2).
3. **Interpolation** between grids via `makima` interpolation (modified Akima, C^1-continuous).

The zeroth-order operator Q^{LH}_0 performs angular averaging of the light-species distribution; the first-order term Q^{LH}_1 captures the drift from the heavy-species mean velocity; the second-order term Q^{LH}_2 accounts for the heavy-species temperature and momentum flux tensor. The heavy-light operators Q^{HL}_0 and Q^{HL}_1 take the form of Fokker-Planck drift and diffusion operators acting on the heavy-species distribution.

### Fourier Spectral (SP) Method

The **SP method** serves as a reference solver, evaluating the full (non-truncated) inter-particle collision operators via a Fourier spectral approach based on Jaiswal-Alexeenko-Hu, adapted to the disparate-mass scaling. This method:

- Uses Gauss-Legendre quadrature for radial integration and uniform angular discretization.
- Employs a custom Fourier transform to handle the epsilon-scaled velocity grids.
- Runs on **GPU** via MATLAB's Parallel Computing Toolbox for performance.

The SP method is accurate for all epsilon but has O(N_v^{2d}) complexity that grows as epsilon decreases.

### Intra-Particle Collision Operator

Both methods use the **Mouhot-Pareschi fast Fourier spectral method** for the same-species collision operators Q^{LL} and Q^{HH}, which achieves O(N_v^d * log(N_v)) complexity for Maxwell molecules.

## Project Structure

```
├── README.md
├── setup_paths.m              # Run first: adds all subdirectories to MATLAB path
│
├── solvers/
│   ├── asymptotic_operator_method.m   # AE method (convergence study variant)
│   ├── spectral_method.m             # SP method (convergence study variant, GPU)
│   ├── solver_asym.m                 # AE time-evolution solver (tracks moments)
│   └── solver_spec.m                 # SP time-evolution solver (tracks moments, GPU)
│
├── utils/
│   ├── parameters.m            # Model constants, velocity/polar grid construction
│   ├── initial_conditions.m    # Bi-modal Maxwellian initial data
│   ├── Maxwellian.m            # 2D Maxwellian distribution evaluation
│   ├── Boltzmann.m             # Intra-particle collision operator (CPU)
│   ├── Boltzmann_gpu.m         # Intra-particle collision operator (GPU)
│   ├── cart2polar.m            # Cartesian → polar grid interpolation
│   ├── polar2cart.m            # Polar → Cartesian grid interpolation
│   ├── legendrepts.m           # Gauss-Legendre quadrature nodes & weights
│   ├── Sinc.m                  # Unnormalized sinc function
│   └── relative_error.m        # Relative L1/L2 error between grid solutions
│
├── experiments/
│   ├── run_convergence_asym.m      # AE convergence study (parametric sweep)
│   ├── run_convergence_spec.m      # SP convergence study (parametric sweep)
│   ├── run_evolution_asym.m        # AE long-time evolution (epochal relaxation)
│   ├── run_evolution_spec.m        # SP long-time evolution (epochal relaxation)
│   ├── postprocess_asym.m          # Tables & plots for AE results
│   ├── postprocess_spec.m          # Tables & plots for SP results
│   ├── postprocess_evolution.m     # Evolution comparison plots
│   └── create_convergence_plots.m  # Log-log convergence plot generator
│
├── figures/                    # Generated EPS figures
└── paper/
    └── submission_file.tex     # Full manuscript (LaTeX source)
```

## Getting Started

### Requirements

- **MATLAB R2020b** or later (uses `sum(..., [1,2])` syntax and `makima` interpolation).
- **Parallel Computing Toolbox** (required for GPU-accelerated SP method).
- A **CUDA-capable GPU** (for `spectral_method.m` and `solver_spec.m`; the AE method runs on CPU only).

### Quick Start

```matlab
% 1. Add project directories to the MATLAB path
setup_paths;

% 2. Run a single case with the AE method
epsilon = 0.1;  Nv = 120;  dt = 0.01;  t_final = 0.5;
params = parameters(epsilon, Nv, dt, t_final);
[fL_init, fH_init] = initial_conditions(params);
[fL, fH, t] = asymptotic_operator_method(fL_init, fH_init, params);

% 3. Visualize the final light-species distribution
figure;
surf(params.v1, params.v2, fL); shading interp;
xlabel('v_1'); ylabel('v_2'); title('f^L(v) at t = 0.5');
```

### Running the Full Experiments

```matlab
% Convergence studies (saves .mat result files)
run_convergence_asym;   % AE method across (epsilon, Nv) grid
run_convergence_spec;   % SP method across (epsilon, Nv) grid (GPU required)

% Long-time evolution studies
run_evolution_asym;     % AE method, tracks velocity & temperature
run_evolution_spec;     % SP method, tracks velocity & temperature (GPU required)

% Post-processing (loads .mat files, prints tables, generates figures)
postprocess_asym;
postprocess_spec;
postprocess_evolution;
```

## Numerical Experiments

The code reproduces the numerical results in the paper:

1. **Convergence study** -- Grid convergence of both methods across multiple epsilon values, demonstrating spectral accuracy of the SP method and the epsilon-independent convergence of the AE method.

2. **Conservation properties** -- Verification that the asymptotic operators satisfy the theoretical mass, momentum, and energy conservation identities to machine precision.

3. **Epochal relaxation** -- Long-time evolution of macroscopic quantities (mean velocity and temperature) showing the three-stage relaxation process, with the AE method matching the SP reference solution.

## License

This project is provided for academic and research purposes.

## Citation

If you use this code in your research, please cite:

```bibtex
@article{hao2024ap,
  title={An efficient Asymptotic-Preserving scheme for the Boltzmann mixture with disparate mass},
  author={Hao, Zhen and Jiang, Ning and Liu, Liu},
  journal={Submitted to SIAM Journal on Scientific Computing},
  year={2024}
}
```
