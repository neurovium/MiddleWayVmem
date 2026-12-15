# Reference results

These are the values the Julia implementation produces, and the values reported
in the paper. Use them to check a fresh run. Every value can be read from the
CSV named in each section header. Contrasts are in mV, times in seconds unless
stated, and the operating point is the bistable model with `g_gj0 = 0.035`.

## 1. Equilibria and Jacobian spectra (`fixed_points_jacobian.csv`)

| model | V* (mV) | dI_ss/dV | eigenvalues (ms⁻¹) | class |
|---|---|---|---|---|
| monostable | −77.802 | +0.826 | −0.8345, −0.0333, −0.0050, −0.0049 | stable |
| bistable | −75.255 | +0.677 | −0.6914, −0.0333, −0.0050, −0.0049 | stable |
| bistable | −34.483 | −0.343 | −0.5274, −0.0335, −0.0050, **+0.0032** | saddle |
| bistable | −27.187 | +0.308 | −0.6179, −0.0335, −0.0050, −0.0025 | stable |

The two stable branches are 48.07 mV apart. The bistable equilibrium conductances
are `g_K = 0.5407`, `g_Cl = 0.1107` on the hyperpolarized branch and
`g_K = 0.0306`, `g_Cl = 0.5738` on the depolarized branch. The saddle has exactly
one unstable direction, and it is one of the slow conductance modes. The monostable
`I_ss` has its minimum, +7.6 µA cm⁻², near −32 mV and never reaches zero there.

## 2. Lattice memory test (`V_final_*`, `gK_final_*`, `gCl_final_*`)

12×12 lattice, 8000 ms after the stimulus is removed.

| model | ⟨V⟩ left | ⟨V⟩ right | contrast | g_K L/R | g_Cl L/R |
|---|---|---|---|---|---|
| monostable | −77.80 | −77.80 | **0.00** | 0.6840 / 0.6840 | 0.1104 / 0.1104 |
| bistable | −27.55 | −75.11 | **47.56** | 0.0322 / 0.5406 | 0.5664 / 0.1107 |

The smallest conductance reached in any run is `g_K = 0.0306`, so the positivity
guard (0.002) is never active.

## 3. All-or-none writing (`threshold_scan.csv`)

Bistable model, 3200 ms memory window.

| I^ext_L (µA cm⁻²) | ≤ 14 | 15 | ≥ 16 |
|---|---|---|---|
| retained contrast | 0.00 | 47.53 | 47.56 |

## 4. Saddle-node boundary (`phase_boundary.csv`)

Critical `a_K*`. The model is bistable for `a_K < a_K*`.

| b_Cl | 0.40 | 0.50 | 0.60 | 0.70 | 0.90 | 1.10 |
|---|---|---|---|---|---|---|
| a_K* | 0.0075 | **0.0155** | 0.0235 | 0.0320 | 0.0500 | 0.0690 |

The operating point `a_K = 0.005` is a factor of about 3 below the boundary.

## 5. Coupling regime (`coupling_sweep.csv`)

| g_gj0 | 0.010 | 0.015 | 0.020 | 0.025 | **0.035** | 0.100 | 0.120 | 0.140 |
|---|---|---|---|---|---|---|---|---|
| voltage-gated | 47.93 | 47.86 | 47.79 | 47.72 | **47.56** | 46.06 | 15.29 | 0.00 |
| constant | 47.22 | 46.51 | 14.74 | 0.00 | **0.00** | 0.00 | 0.00 | 0.00 |

The voltage-gated junction widens the retention window about 7-fold, from about
0.017 to about 0.12 mS cm⁻².

## 6. Numerical checks (`convergence.csv`, `replicates.csv`)

| dt (ms) | 0.4 | 0.2 | 0.1 | 0.05 |
|---|---|---|---|---|
| contrast | 47.5627 | 47.5627 | 47.5627 | 47.5627 |

| lattice N | 12 | 16 | 24 | 32 |
|---|---|---|---|---|
| contrast | 47.5627 | 47.6891 | 47.8155 | 47.8787 |

With 24 random initial lattices per model, the bistable model retains the domain
24/24 times (47.5627 mV, range 3.8×10⁻¹² mV) and the monostable model 0/24 times.

## 7. Heterogeneity (`heterogeneity.csv`)

24 draws per condition. "Retain" means contrast > 23.78 mV.

| s | gated 0.035: retain | gated: median contrast [min, max] | constant 0.035: retain | constant 0.020: retain | fraction locally monostable | SD V, hyperpolarized half |
|---|---|---|---|---|---|---|
| 0.00 | 24/24 | 47.56 | 0/24 | 0/24 | 0.000 | 0.19 |
| 0.05 | 24/24 | 47.49 [47.28, 47.69] | 0/24 | 0/24 | 0.000 | 0.63 |
| 0.10 | 24/24 | 46.02 [40.59, 47.66] | 0/24 | 0/24 | 0.037 | 1.23 |
| 0.20 | 24/24 | 36.60 [27.93, 43.71] | 0/24 | 0/24 | 0.175 | 2.47 |
| 0.30 | 21/24 | 30.40 [18.50, 41.13] | 0/24 | 0/24 | 0.256 | 3.59 |
| 0.50 | 12/24 | 23.84 [16.29, 32.32] | 0/24 | 0/24 | 0.359 | 7.54 |

Within the hyperpolarized domain, the CV of `g_K` equals `s`, while the voltage
dispersion stays 4–6 times smaller. With gated junctions (`s > 0`), retained
contrast and the surviving fraction of the depolarized domain correlate at
r = 0.998. The smallest `g_K` reached in any heterogeneity run is 0.0063.

## 8. Junction kinetics (`junction_kinetics*.csv`)

| τ_gj (ms) | 0 | 1000 | 2000 | 2500 | 3000 | 5000 | 10000 |
|---|---|---|---|---|---|---|---|
| written | 78.52 | 77.23 | 76.86 | 76.77 | 76.71 | 76.59 | 76.49 |
| retained (8 s) | 47.56 | 47.56 | 47.51 | 47.45 | 0.00 | 0.00 | 0.00 |

The critical `τ_gj*` lies between 2.5 and 3 s. After a run that retains the
domain, wall bonds settle at `g = 0.0064` (≈ `g_gj0`/5.5). The upper edge of the
retention window moves from 0.10–0.12 (`τ_gj = 0`) to 0.06–0.08 (1 s) to
0.025–0.030 (5 s). The lower edge does not move. At `τ_gj = 5` s the written
contrast is 76.588 / 76.585 / 76.583 / 76.582 mV at `dt` = 0.4 / 0.2 / 0.1 / 0.05 ms.

## 9. Channel noise (`stochastic_*.csv`)

Lifetime of the written domain in s. Lattice values are the median [min, max] over
24 replicates, censored at 200 s. Isolated-cell values are the exponential MLE,
censored at 600 s.

| N_ch | 4 | 6 | 8 | 10 | 12 | 15 | 16 | 17 | 18 | 20, 25, 30 |
|---|---|---|---|---|---|---|---|---|---|---|
| lattice | 1.02 | 1.58 | 2.42 | 3.74 | 5.72 | 13.7 | 20.6 | 40.6 | 106 (22/24 died) | no loss in 200 s |
| isolated cell | 0.73 | 1.45 | 2.51 | 7.17 | 23.5 | 2.1×10³ (6/24) | 4.6×10³ (3/24) | 1.4×10⁴ (1/24) | no loss in 600 s | no loss in 600 s |

At the operating point, the depinning threshold lies between `N_ch` = 18 and 20.

Results at `N_ch = 12`:

| varied factor | values → median lifetime (s) |
|---|---|
| `g_gj0`, gated | 0 → 15.8, 0.010 → 11.1, 0.020 → 8.5, 0.035 → 5.7, 0.060 → 3.6, 0.090 → 2.5 |
| `g_gj0`, constant | 0.010 → 3.5, 0.015 → 2.5 |
| `a_K` | 0.0025 → 20.1, 0.005 → 5.7, 0.0075 → 3.1, 0.010 → 2.0, 0.0125 → 1.0 |
| lattice `N` | 8 → 4.2, 12 → 5.7, 16 → 6.8, 24 → 9.2 |
| `dt` (ms) | 0.2 → 5.60, 0.1 → 5.72, 0.05 → 5.69, 0.025 → 5.98 |

The depinning threshold moves with coupling: `N_ch` 15–17 at `g_gj0 = 0.010`,
18–20 at 0.035, and 50–70 at 0.090. At `g_gj0 = 0.010` and `N_ch = 15`,
16/24 replicates died, with a median of 173.6 s.
