# Quasi-1D de Laval nozzle flow with MacCormack's method

This MATLAB project solves inviscid, compressible, quasi-one-dimensional flow through a converging-diverging nozzle. It reproduces the conservative formulation and shock-capturing case in Chapter 7 of John D. Anderson's *Computational Fluid Dynamics: The Basics with Applications*, then adds analytical verification, convergence diagnostics, parameter sweeps, automated tests, and reproducible result exports.

## What the solver includes

- Choked, isentropic subsonic-supersonic flow with a supersonic exit.
- Subsonic-supersonic-subsonic flow with a captured normal shock.
- Explicit two-step MacCormack predictor-corrector time marching.
- Anderson's pressure-switch artificial viscosity and an optional conservative face-flux variant.
- Area-Mach, isentropic, and normal-shock reference solutions.
- Exit-pressure, artificial-viscosity, and CFL studies.
- Residual histories, mass-flow diagnostics, shock location/strength measurements, plots, CSV files, and a MAT file.

## Quick start

Requires MATLAB R2021a or newer and no additional toolboxes.

```matlab
results = De_Laval_Nozzle_Flow();
```

Run a baseline case without plots or parameter sweeps:

```matlab
settings.verbose = false;
settings.runParameterSweeps = false;
settings.makePlots = false;
results = De_Laval_Nozzle_Flow(settings);
```

Save the complete study under `results/`:

```matlab
settings.saveResults = true;
results = De_Laval_Nozzle_Flow(settings);
```

Use Anderson's Chapter 7 nodal pressure-switch dissipation instead of the default conservative flux-form extension:

```matlab
settings.dissipationForm = 'anderson';
results = De_Laval_Nozzle_Flow(settings);
```

Run the tests:

```matlab
results = runtests('tests');
assertSuccess(results)
```

## Governing formulation

The nondimensional nozzle geometry is

```text
A(x) = 1 + 2.2(x - 1.5)^2,   0 <= x <= 3,
```

with the throat at `x = 1.5`, where `A = 1`. The conservative quasi-1D Euler equations are written as

```text
dU/dt + dF/dx = J,
```

using

```text
U1 = rho A
U2 = rho A V
U3 = rho A [T/(gamma-1) + gamma V^2/2]
```

and

```text
F1 = U2
F2 = U2^2/U1 + (gamma-1)/gamma [U3 - gamma U2^2/(2U1)]
F3 = gamma U2 U3/U1 - gamma(gamma-1)U2^3/(2U1^2)
J2 = (p/gamma) dA/dx,   J1 = J3 = 0.
```

Primitive variables follow from

```text
rho = U1/A
V   = U2/U1
T   = (gamma-1)[U3/U1 - gamma V^2/2]
p   = rho T
M   = V/sqrt(T).
```

These expressions match Anderson's conservation-form development. The code uses `gamma = 1.4`.

## Numerical algorithm

For each iteration, `solve_de_laval` performs the following operations:

1. Recover `rho`, `V`, `T`, and `p` from the conservative state.
2. Set the global stable time step to `CFL*dx/max(|V| + sqrt(T))`. This is equivalent to taking the minimum of Anderson's local CFL steps.
3. Predict the interior state with a forward spatial difference.
4. Apply the inlet and exit boundary conditions to the predicted state.
5. Re-evaluate the flux and source terms.
6. Correct with a backward spatial difference and average the two stages.
7. Reapply the boundary conditions and reject nonphysical states.
8. Stop when the normalized conservative-state update is below the requested tolerance.

At the subsonic inlet, `rho = T = 1` and velocity is extrapolated. A supersonic exit extrapolates all three conservative variables. A subsonic exit extrapolates density and velocity while prescribing `p_e/p_0` through `U3`.

## Comparison with Anderson, Chapter 7

| Item | Anderson Chapter 7 | This repository |
|---|---|---|
| Physical model | Inviscid, compressible, quasi-1D nozzle flow | Same |
| Geometry | `A = 1 + 2.2(x-1.5)^2` on `0 <= x <= 3` | Same |
| Nondimensionalization | Reservoir stagnation quantities and `a_0` | Same |
| Time integration | Explicit MacCormack method | Same |
| CFL limit | Minimum local acoustic/convective time step | Equivalent global minimum |
| Section 7.3 nonconservation solver | Included in the book | Not implemented |
| Section 7.5 conservation solver | Conservative `U`, `F`, and `J` system | Implemented directly |
| Section 7.6 shock case | Conservation form, `p_e/p_0 = 0.6784`, pressure-switch viscosity | Implemented |
| Artificial viscosity | Nodal second difference multiplied by a pressure sensor | Available as `'anderson'` |
| Default dissipation | Textbook nodal term | `'flux'`: a face-flux extension that preserves global conservation |
| Stopping rule | Predetermined iterations and inspection of convergence | Residual tolerance plus maximum-iteration guard |
| Verification | Intermediate tables and plotted steady solution | Analytical area-Mach/isentropic/normal-shock comparison and quantitative errors |
| Extra studies | Primarily teaching cases | Back-pressure, viscosity, and CFL sweeps |

The code therefore corresponds most closely to Sections 7.5 and 7.6. It does not reproduce the book's nonconservation-form solver or the purely subsonic teaching case. The default flux-form dissipation is an explicit extension, not a claim about Anderson's original discretization.

## Analytical checks

For the supplied geometry and `gamma = 1.4`, useful reference values are:

| Quantity | Analytical value |
|---|---:|
| Isentropic exit Mach number | 3.358968 |
| Sonic-throat pressure ratio, `p*/p0` | 0.528282 |
| Shock position for `p_e/p_0 = 0.6784` | 2.099331 |
| Upstream shock Mach number | 2.070006 |
| Downstream shock Mach number | 0.565889 |
| Shock pressure ratio, `p2/p1` | 4.832411 |
| Exit Mach number after the shock | 0.143076 |

The numerical shock is spread over several cells by artificial viscosity, so the measured jump depends on grid spacing and the sampling rule. Check both the analytical error fields and grid refinement before treating shock-strength digits as converged.

## Main settings

| Field | Default | Meaning |
|---|---:|---|
| `numberOfNodes` | 121 | Uniform nodes; must be odd so the throat is a node |
| `CFL` | 0.5 | Courant number |
| `maximumIterations` | 20000 | Iteration safety limit |
| `minimumIterations` | 500 | Earliest convergence check |
| `convergenceTolerance` | `1e-8` | Normalized state-update tolerance |
| `referenceExitPressure` | 0.6784 | Shock-case `p_e/p_0` |
| `referenceArtificialViscosity` | 0.20 | Shock-capturing coefficient |
| `dissipationForm` | `'flux'` | `'flux'` or `'anderson'` |
| `runParameterSweeps` | `true` | Run back-pressure, viscosity, and CFL studies |
| `makePlots` | `true` | Create verification/study figures |
| `saveResults` | `false` | Write MAT, CSV, and PNG outputs |

## Repository layout

```text
De_Laval_Nozzle_Flow.m       Self-contained solver, theory, studies, and plots
tests/                       MATLAB unit tests
.github/workflows/           GitHub Actions test workflow
CITATION.cff                 Software citation metadata
LICENSE                      MIT license
```

## Limitations

- Quasi-one-dimensional, inviscid, calorically perfect-gas model.
- Uniform grid and explicit time marching; this is a teaching/research-verification code, not a production nozzle solver.
- Captured shocks are intentionally smeared. Grid-convergence and artificial-viscosity studies are necessary for quantitative shock metrics.
- No dimensional thrust, viscous loss, boundary-layer displacement, heat transfer, chemistry, or variable heat-capacity model.

## Reference

J. D. Anderson, *Computational Fluid Dynamics: The Basics with Applications*, McGraw-Hill, 1995, Chapter 7, “Numerical Solutions of Quasi-One-Dimensional Nozzle Flows.” ISBN 978-0-07-001685-9.

