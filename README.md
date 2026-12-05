# Tails in 5+1 dimensions

Julia code for a spherically symmetric, massless Einstein–Klein–Gordon
evolution outside a Schwarzschild–Tangherlini black hole. It ports the module
layout of [tails_three_plus_one](https://github.com/DancingAnYoN/tails_three_plus_one/tree/24b98e9)
to five spatial dimensions. The starting equations are §5.3 of the supplied
Einstein–Klein–Gordon derivation. See [EQUATIONS.md](EQUATIONS.md) for the
mass normalization and the discretization.

## Run

From the repository root with Julia 1.10 or later:

```sh
julia --project=. scripts/run_simulation.jl --smoke --vacuum
julia --project=. scripts/run_constrained.jl --quick
julia --project=. -e 'using Pkg; Pkg.test()'
```

The two runners share the physical modules. The baseline advances both
$a$ and $B$ and projects $a$ onto the Hamiltonian constraint. The
constraint-solved runner instead uses only the radial solve for $a$.
Both reconstruct $A$ from the momentum constraint and hold the horizon
at the first coordinate grid point.

Use `--fixed-background` for a test scalar with backreaction disabled, or
`--vacuum` to evolve a vanishing scalar. `--J`, `--tmax`, and `--dr` take
values in units of the initial horizon radius $R_0$. The default observers
are at $J/R_0=10,30,50$. `--amplitude` sets the Gaussian pulse amplitude.
For example:

```sh
julia --project=. scripts/run_simulation.jl --long --J 30 --amplitude 1e-4
julia --project=. scripts/run_simulation.jl --long --J 30 --amplitude 1e-4 --fixed-background
julia --project=. scripts/fit_tail.jl results/long_T1200_J30_eps0.0001 --tmin 200 --tmax 500
julia --project=. scripts/fit_tail.jl results/long_T1200_J30_eps0.0001 --tmin 500 --tmax 1200
```

`--long` uses $r_{\max}=1400R_0$ and $t_{\max}=1200R_0$. The fit
commands use observer time $T=t-f$, apply the continuum outer-boundary
cut in grid time $t$, and save the most recent usable fit to `tail_fit.csv` in
the run directory. Each fit reports the plain power law and the fits with
one and two inverse-time corrections. See [VALIDATION.md](VALIDATION.md)
for measured slopes and the limits of the Float64 test-field run.

For a custom duration with the outer boundary placed beyond causal reach:

```sh
julia --project=. scripts/run_TJ.jl 1200 30 --dr 0.125 --no-plot
```

For programmatic use, `Config` takes grid coordinates and times in code
units. The default `M0 = 0.5` gives $R_0=(2M_0)^{1/3}=1$.

```julia
using MMIEF
p = Config(rmax=180.0, dr=0.125, tmax=80.0, observers=[30.0],
           pulse_amplitude=1e-4)
run = run_constraint_solved(p)
save_run(run, "results/example")
```

## Outputs

| File | Contents |
| --- | --- |
| `config.toml`, `metadata.toml` | Settings, dimension, method, units and schema version |
| `observers.csv` | $t,T,J_{\rm obs},\varphi$ at each fixed areal radius |
| `phi_J30.csv` | Grid time $t$ and $\varphi$ for the observer at $J=30$ |
| `diagnostics.csv` | Horizon and outer mass parameters, shift and constraint residuals |
| `snapshots.csv` | Radial profiles of $J^2\varphi$ |
| `final_state.csv` | Final numerical grid and evolved fields |

Use `load_run` with output from this solver. Schema 2 records the 5+1
mass convention and the $J^2\varphi$ profiles.

## Optional visualization

The core uses only the Julia standard library. The separate `viz/`
environment needs a working OpenGL display.

```sh
julia --project=viz -e 'using Pkg; Pkg.develop(path=abspath(".")); Pkg.instantiate()'
julia --project=viz scripts/render_tail.jl results/long_T1200_J30_eps0.0001
julia --project=viz scripts/render_movie.jl results/constrained_quick
julia --project=viz scripts/render_dashboard.jl results/constrained_quick
julia --project=viz scripts/render_observer_history.jl results/constrained_quick
```
