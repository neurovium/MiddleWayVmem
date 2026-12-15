# Output files

All outputs are comma-separated with **no header row**. Units: mV, ms,
mS cm⁻², µA cm⁻². Column numbers below start at 1. `<model>` is `monostable` or
`bistable`. A model code of `0` means monostable and `1` means bistable.

Lattice maps (`N × N` grids) are stored as row `i` × column `j` of the lattice. The
left half is columns 1…N/2.

## Deterministic stages

| file | stage | columns |
|---|---|---|
| `fixed_points_jacobian.csv` | `fp` | model code, `V*`, `dI_ss/dV`, `Ca*`, `g_K*`, `g_Cl*`, eigenvalues 1–4 (descending, ms⁻¹) |
| `iv_curve.csv` | `iv` | `V`, `I_ss` monostable, `I_ss` bistable |
| `V_free_<model>.csv`, `V_driven_<model>.csv`, `V_final_<model>.csv` | `lattice` | 12×12 map of `V` at the end of the free run, the writing phase and the memory test |
| `gK_final_<model>.csv`, `gCl_final_<model>.csv`, `Ca_final_<model>.csv` | `lattice` | 12×12 maps at the end of the memory test |
| `trace_<model>.csv` | `lattice` | `t`, `⟨V⟩_left`, `⟨V⟩_right`, every 10 ms |
| `threshold_scan.csv` | `threshold` | `I^ext_L`, retained contrast (3200 ms window) |
| `phase_grid.csv` | `phase` | 181 × 241 grid of root counts of `I_ss` (rows: `b_Cl`, columns: `a_K`; 3 means bistable) |
| `phase_axes_aK.csv`, `phase_axes_bCl.csv` | `phase` | grid axes |
| `phase_boundary.csv` | `phase` | `b_Cl`, critical `a_K*` (largest bistable `a_K`; NaN if none) |
| `coupling_sweep.csv` | `coupling` | `g_gj0`, contrast with voltage-gated junctions, contrast with constant junctions |
| `convergence.csv` | `convergence` | kind (`0` = step size, `1` = lattice size), value (`dt` or `N`), contrast |
| `replicates.csv` | `replicates` | model code, mean, sd, min, max of contrast over 24 initial lattices |

## `heterogeneity`

`heterogeneity.csv`: one row per (spread, draw, junction type).

| col | content |
|---|---|
| 1 | spread `s` (CV) |
| 2 | draw (1–24) |
| 3 | junction: `1` voltage-gated, `0` constant |
| 4 | `g_gj0` |
| 5 | retained contrast |
| 6 | written contrast (end of stimulus) |
| 7 | retained (`1` if contrast > 23.78 mV) |
| 8, 9 | fraction of left / right cells above the branch midpoint (−51.22 mV) |
| 10, 11 | SD of `V` within the left / right half |
| 12–15 | mean `g_K` left, CV `g_K` left, mean `g_K` right, CV `g_K` right |
| 16–19 | the same for `g_Cl` |
| 20–23 | realized CV of `a_K`, `b_K`, `a_Cl`, `b_Cl` in this draw |
| 24 | fraction of cells that are locally monostable |
| 25, 26 | smallest `g_K`, `g_Cl` reached during the run |

Maps for the first draw with voltage-gated junctions, at `s` = 0.10 (`het010`) and
0.20 (`het020`): `V_final_hetXXX.csv`, `gK_final_hetXXX.csv`, `gCl_final_hetXXX.csv`,
and the parameter fields `aK_field_hetXXX.csv`, `bK_field_…`, `aCl_field_…`,
`bCl_field_…`.

## `junction_kinetics`

| file | columns |
|---|---|
| `junction_kinetics.csv` | `τ_gj` (ms), retained contrast at 8 s, written contrast, retained contrast at 32 s, mean wall-bond `g`, mean bulk-bond `g` |
| `junction_kinetics_window.csv` | `g_gj0`, retained contrast at `τ_gj` = 0, 1 s, 5 s |
| `junction_kinetics_dt.csv` | `dt`, written contrast, retained contrast (`τ_gj = 5` s) |
| `junction_trace_tauXXXXX.csv`, `junction_trace_constant.csv` | `t`, `⟨V⟩_left`, `⟨V⟩_right`, mean wall-bond `g`, every 10 ms (`XXXXX` = `τ_gj` in ms) |

## Stochastic stages

**Summary row** (14 columns, written by `summarise`). Times are in ms.

| col | content |
|---|---|
| 1 | `N_ch` |
| 2 | `γ` (mS cm⁻² per open channel) |
| 3 | number of replicates that died (out of 24) |
| 4 | total time at risk |
| 5 | exponential MLE of the lifetime (`Inf` if none died) |
| 6, 7 | 95% CI of the MLE |
| 8 | surviving fraction |
| 9 | median lifetime over all 24 (censored = window); NaN unless > 12 died |
| 10, 11 | mean, SD of lifetime; NaN unless all died |
| 12, 13 | min, max lifetime (censored = window) |
| 14 | fraction of steps at which the zero clamp acted (NaN for the isolated cell) |

| file | stage | columns |
|---|---|---|
| `stochastic_lattice_summary.csv` | `stochastic` | summary row per `N_ch`, 12×12 lattice, `g_gj0 = 0.035` |
| `stochastic_lattice_reps.csv` | `stochastic` | `N_ch`, `γ`, replicate, lifetime (censored → 200000), censored flag, clamp fraction |
| `stochastic_single_summary.csv` | `stochastic` | summary row per `N_ch`, isolated cell (600 s window) |
| `stochastic_single_reps.csv` | `stochastic` | `N_ch`, `γ`, replicate, lifetime (censored → 600000), censored flag |
| `stochastic_trace_NchXXX.csv` | `stochastic` | `t`, contrast, every 20 ms, one uncensored run (`N_ch` = 6, 10, 15, 25) |
| `stochastic_profile_NchXXX.csv` | `stochastic` | `t`, then the number of depolarized cells (`V > −50` mV) in each of the 12 columns |
| `stochastic_coupling.csv` | `stochastic_secondary` | `g_gj0`, junction (`1` gated, `0` constant), summary row (`N_ch = 12`) |
| `stochastic_coupling_threshold.csv` | `stochastic_secondary` | `g_gj0`, summary row; `N_ch` scans at `g_gj0` = 0.010 and 0.090 |
| `stochastic_aK.csv` | `stochastic_secondary` | `a_K`, summary row (`N_ch = 12`) |
| `stochastic_size.csv` | `stochastic_secondary` | `N`, summary row (`N_ch = 12`) |
| `stochastic_dt_check.csv` | `stochastic_convergence` | `dt`, summary row (`N_ch = 12`) |
