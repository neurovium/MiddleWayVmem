# Model specification

This page describes what `julia/bioelectric_lattice.jl` implements. The Python
replica implements the same thing.

## Lattice

`N × N` cells (default `N = 12`) with periodic boundaries. Each cell is coupled to
its four nearest neighbors. Cell `(i, j)` is row `i`, column `j`. The **left half**
is columns `1 … N/2` and the **right half** is columns `N/2+1 … N`.

## Equations

For each cell `i`:

```
C_m dV_i/dt   = −I_i^ion + I_i^gap + I_i^ext

I_i^ion       = g_L0 (V_i − E_L) + g_K,i (V_i − E_K) + g_Cl,i (V_i − E_Cl) + I_i^Ca
I_i^Ca        = g_Ca(V_i) (V_i − E_Ca),        g_Ca(V) = g_Ca0 / (1 + exp(−(V + 18)/5))

I_i^gap       = Σ_{j ∈ nbr(i)} g_gj(V_j − V_i) · (V_j − V_i)
g_gj(ΔV)      = g_gj0 / (1 + (|ΔV| / V_0)²)          voltage-gated junction
                (constant-junction control: g_gj(ΔV) = g_gj0)

dCa_i/dt      = −k_Ca I_i^Ca − (Ca_i − Ca_0)/τ_Ca
τ_g dg_K,i/dt = g_K^∞(V_i, Ca_i)  − g_K,i
τ_g dg_Cl,i/dt= g_Cl^∞(V_i, Ca_i) − g_Cl,i

g_K^∞(V, Ca)  = [a_K  + b_K  σ((V + 45)/6)]  / (1 + 0.2 Ca)
g_Cl^∞(V, Ca) = [a_Cl + b_Cl σ(−(V + 35)/6)] · (1 + 0.4 Ca / (Ca + 0.3))
σ(x)          = 1 / (1 + eˣ)                          (decreasing in x)
```

Because `σ` is decreasing, `g_K^∞` is large when the cell is hyperpolarized and
`g_Cl^∞` is large when it is depolarized. With `E_K = −90 mV` and `E_Cl = −25 mV`,
each conductance is therefore up-regulated where its own reversal potential
reinforces the existing deviation. This positive feedback is what makes local
bistability possible.

## Parameters

| symbol | value | unit |
|---|---|---|
| `C_m` | 1.0 | µF cm⁻² |
| `E_K, E_Cl, E_L, E_Ca` | −90, −25, −15, +60 | mV |
| `g_L0` | 0.04 | mS cm⁻² |
| `g_Ca0` | 0.015 | mS cm⁻² |
| `g_gj0` | 0.035 (operating point) | mS cm⁻² |
| `V_0` | 22 | mV |
| `τ_Ca` | 30 | ms |
| `τ_g` | 200 | ms |
| `k_Ca` | 0.02 | – |
| `Ca_0` | 0.10 | – (dimensionless) |
| `b_K, a_Cl, b_Cl` | 0.55, 0.10, 0.50 | mS cm⁻² |
| **`a_K`** | **0.150 (monostable), 0.005 (bistable)** | mS cm⁻² |

`a_K` is the only difference between the two parameter sets (`MODELS` in both
implementations).

## Protocol (every lattice run)

| phase | duration | stimulus `I^ext` (µA cm⁻²) |
|---|---|---|
| free run | 800 ms | 0 |
| writing | 600 ms | +20 on the left half, −3 on the right half |
| memory test | 8000 ms (3200 ms in the `threshold` sweep) | 0 |

Initial state: `V_i = −50 + 6·z_i` mV with `z_i` standard normal (seed 42 unless
stated), `g_K = 0.35`, `g_Cl = 0.25`, `Ca = Ca_0`.

**Retained contrast** = `⟨V⟩_left − ⟨V⟩_right` at the end of the memory test.

## Numerics

- **Integrator.** Explicit Euler, `dt = 0.4` ms. Phase durations are given in ms,
  not in steps, so changing `dt` does not change the simulated time. The
  `convergence` stage repeats the run at `dt` = 0.2, 0.1 and 0.05 ms.
- **Equilibria.** Roots of the steady-state current `I_ss(V)`, in which `Ca`,
  `g_K` and `g_Cl` are set to their steady-state values. This reduction is used
  only to *locate* equilibria. It is not an adiabatic elimination: the
  conductances are the slow variables.
- **Stability.** Classified from the eigenvalues of the full 4×4 Jacobian in
  `(V, Ca, g_K, g_Cl)` (central finite differences), not from the sign of
  `dI_ss/dV`.
- **Phase boundary.** Count of sign changes of `I_ss` on a 4001-point grid over
  −95…10 mV. Three roots means bistable.
- **Positivity guard.** Conductances are floored at `GFLOOR = 0.002` mS cm⁻². This
  is a numerical safeguard, not a model parameter. The `lattice` stage records the
  smallest conductance reached (`g_K = 0.0306`) to show that the floor is never
  active.
- **Determinism.** The model is deterministic. Apart from the `heterogeneity` and
  `stochastic*` stages, the only random element is the initial lattice. The
  24-replicate stage is a reproducibility check, not a dispersion estimate.

## Extension stages

Each extension changes one factor relative to the reference model above.

### `heterogeneity`: cell-to-cell parameter spread

The four regulated-conductance parameters are drawn independently for each cell
from a lognormal distribution with the model value as its mean and coefficient of
variation `s`:

```
x_i = x · exp(σ z_i − σ²/2),     σ² = ln(1 + s²),    s ∈ {0, 0.05, 0.10, 0.20, 0.30, 0.50}
```

There are 24 draws per `s`, and every run uses the seed-42 initial lattice. Each
draw is run with voltage-gated junctions (`g_gj0 = 0.035`) and, as a control, with
constant junctions (`g_gj0 = 0.035` and `0.020`). A draw "retains" the domain if
its contrast exceeds half the reference contrast (23.78 mV).

### `junction_kinetics`: finite junctional gating time

Each bond `e` carries its own conductance, which relaxes toward the instantaneous
gate value:

```
τ_gj dg_e/dt = g_gj(ΔV_e) − g_e,       g_e(0) = g_gj0
```

`τ_gj = 0` is the reference instantaneous gate. The stage sweeps
`τ_gj` from 0 to 10 s at the operating point, maps the retention window in `g_gj0`
at `τ_gj` = 0, 1 and 5 s, and runs a step-size check at `τ_gj = 5` s.

### `stochastic*`: finite channel numbers

A fast fluctuation `ξ_s` is added to each regulated conductance in the membrane
equation only:

```
I^ion uses  max(0, g_K + ξ_K)  and  max(0, g_Cl + ξ_Cl)
ξ_s : Ornstein–Uhlenbeck, stationary variance γ·g_s, correlation time τ_c = 2 ms
```

This is the diffusion approximation of binomial open-channel statistics. `γ` is
reported as `N_ch = 0.5 mS cm⁻² / γ`, the number of open channels a cell needs to
realize 0.5 mS cm⁻². The slow variables `g_K`, `g_Cl` and `Ca`, and the
background and calcium conductances, stay deterministic.

- Step `dt = 0.1` ms with the **exact** one-step OU update. A first-order OU step
  at `dt = 0.2` ms biases lifetimes by about 8%.
- Each run starts from the deterministic written state (end of the reference
  memory test). The **lifetime** is the first time the contrast falls below half
  its initial value (23.78 mV). Contrast is checked every 10 ms.
- There are 24 replicates per condition, each with its own seeded `Xoshiro`
  generator. Runs are censored at 200 s for the lattice and 600 s for the isolated
  cell.
- The isolated cell starts at the depolarized equilibrium (−27.187 mV). Its
  lifetime is the first passage below −55 mV.
- The zero clamp on the effective conductance is counted and reported (column
  `clamp`), never tuned.
- Lattice summaries report the median and range. The median is taken over all 24
  replicates, with censored ones set to the window length, and is defined only
  when more than half died. Isolated-cell summaries report the censored
  exponential MLE with a 95% CI (Wilson–Hilferty χ² approximation).

These stages are the only ones for which dispersion statistics are meaningful.
