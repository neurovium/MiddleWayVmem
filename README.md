# MiddleWayVmem: bioelectric lattice simulations

Simulation code for

> N. Dehghani, *The Middle Way in Cellular Information Processing: Bioelectric
> Patterns as a Mesoscopic Computational Layer.*

The model is a lattice of non-excitable cells. Each cell has a membrane potential,
an intracellular calcium variable, and slowly regulated K⁺ and Cl⁻ conductances.
Neighboring cells are joined by gap junctions whose conductance falls with the
transjunctional voltage. The code asks three questions:

1. When does a single cell have two stable resting potentials (local bistability)?
2. Can a lattice of such cells keep a written spatial pattern after the stimulus
   is removed (pattern memory)?
3. Which junctional coupling regimes let two stable states coexist as domains,
   and how robust are those domains to cell-to-cell heterogeneity, slow junction
   kinetics and channel noise?

No parameter is fitted to data. Read the outputs as statements about a class of
dynamical systems, not as quantitative predictions for a particular preparation.

## Which implementation is authoritative

| | role |
|---|---|
| **`julia/bioelectric_lattice.jl`** | **Authoritative.** Every number, table and figure in the paper was produced by this file. The CSVs in `results/` are its output. |
| `python/bioelectric_lattice.py` | **Replica.** Same equations, integrator, protocol, stages and output file names, written for readers without Julia. It is not bit-identical to the Julia code (see below). |
| `python/make_figures.py` | Draws paper Figs. 1–7 from the CSVs in `results/`. It runs no simulation. |

The two implementations differ in one place: their pseudo-random number
generators. NumPy and Julia produce different random streams from the same seed,
so the initial lattice, the heterogeneity draws and the channel-noise streams are
not the same. In practice:

- **Deterministic stages** (`fp iv lattice threshold phase coupling convergence
  replicates junction_kinetics`) give the same results to printed precision. Both
  attractors are strongly contracting, so the random initial lattice does not
  affect the result (the `replicates` stage shows this).
- **`heterogeneity` and the `stochastic*` stages** agree *statistically*, not
  replicate by replicate. For example, with its own draws the Python heterogeneity
  stage retains the domain in 24/24, 22/24 and 15/24 draws at `s` = 0.20, 0.30 and
  0.50, against 24/24, 21/24 and 12/24 for Julia.

If the two ever disagree beyond this, trust the Julia result.

## Repository layout

```
.
├── julia/
│   ├── bioelectric_lattice.jl   authoritative model; all simulation stages
│   ├── Project.toml             Julia environment (standard library only)
│   └── Manifest.toml
├── python/
│   ├── bioelectric_lattice.py   NumPy replica of the Julia model
│   ├── make_figures.py          Figs. 1–7 from results/*.csv
│   └── requirements.txt
├── results/                     reference output of the Julia code (CSV, no headers)
├── figures/                     Figs. 1–7 as pdf / svg / png
├── LICENSE                      MIT
└── docs/
    ├── MODEL.md                 equations, parameters, protocol, numerics
    ├── OUTPUTS.md               column layout of every CSV
    └── RESULTS.md               reference values for checking a run
```

## Requirements

- **Julia** ≥ 1.9 (tested with 1.11.6). The model uses only the standard library
  (`Random`, `DelimitedFiles`, `Printf`, `Statistics`, `LinearAlgebra`), so nothing
  needs to be downloaded.
- **Python** ≥ 3.10 with NumPy and Matplotlib (tested with Python 3.13,
  NumPy 2.5, Matplotlib 3.11). Python is needed for the figures, and for the
  replica if you do not use Julia.

```bash
pip install -r python/requirements.txt
```

## Quick start

Run these commands from the repository root.

```bash
# Authoritative run: all stages, multithreaded. Writes to results/.
julia --project=julia -t auto julia/bioelectric_lattice.jl

# Selected stages only
julia --project=julia -t auto julia/bioelectric_lattice.jl fp lattice coupling

# Figures 1-7 from results/
python python/make_figures.py
python python/make_figures.py stochastic          # one figure

# Python replica. Writes to results_python/, so the reference CSVs are left alone.
python python/bioelectric_lattice.py fp lattice
```

Environment variables:

| variable | used by | effect |
|---|---|---|
| `MIDDLEWAY_OUT` | both simulation scripts | output directory for CSVs (Julia default `results/`, Python default `results_python/`) |
| `MIDDLEWAY_RESULTS` | `make_figures.py` | directory to read CSVs from (default `results/`) |
| `MIDDLEWAY_FIGURES` | `make_figures.py` | directory to write figures to (default `figures/`) |

To check a fresh Julia run against the shipped results without overwriting them:

```bash
MIDDLEWAY_OUT=/tmp/mw julia --project=julia -t auto julia/bioelectric_lattice.jl fp lattice
for f in /tmp/mw/*.csv; do cmp -s "$f" "results/$(basename "$f")" && echo "same  $f" || echo "DIFF  $f"; done
```

The deterministic stages reproduce the shipped CSVs byte for byte. The stochastic
stages use fixed seeds (`Random.Xoshiro`) and are reproducible on the same Julia
version. Results from multithreaded runs do not depend on the thread count,
because each replicate has its own seeded generator.

## Stages

Name stages on the command line in any order. If none are named, all of them run
in the order below. Times are for the Julia code on a laptop with `-t auto`. The
Python replica is several times slower overall, and about ten times slower on the
stochastic stages.

| stage | what it computes | paper | approx. time |
|---|---|---|---|
| `fp` | equilibria of the single-cell model and full 4×4 Jacobian spectra | Fig. 2a | < 1 s |
| `iv` | steady-state current `I_ss(V)` for both parameter sets | Fig. 2a | < 1 s |
| `lattice` | 12×12 write-and-hold protocol, monostable vs bistable | Fig. 3 | seconds |
| `threshold` | retained contrast vs stimulus amplitude (all-or-none writing) | Fig. 2c | seconds |
| `phase` | saddle-node boundary in the (`a_K`, `b_Cl`) plane | Fig. 2b | seconds |
| `coupling` | retained contrast vs `g_gj0`, voltage-gated vs constant junctions | Fig. 4 | seconds |
| `convergence` | step-size and lattice-size checks | Appendix | ~1 min |
| `replicates` | 24 random initial lattices per model | Appendix | seconds |
| `heterogeneity` | lognormal cell-to-cell parameter spread `s` | Fig. 5 | minutes |
| `junction_kinetics` | finite junctional gating time constant `τ_gj` | Fig. 6 | ~30 s |
| `stochastic` | channel-noise lifetime of the written domain vs `N_ch`; isolated-cell escape | Fig. 7a–c | ~10 min |
| `stochastic_secondary` | lifetime vs coupling, threshold vs coupling, `a_K`, lattice size | Fig. 7d–f | ~10 min |
| `stochastic_convergence` | step-size check of the stochastic integrator | Appendix | minutes |

Which CSV each figure reads:

| figure | CSVs |
|---|---|
| Fig. 1 (schematic) | none |
| Fig. 2 | `iv_curve`, `fixed_points_jacobian`, `phase_grid`, `phase_axes_*`, `phase_boundary`, `threshold_scan` |
| Fig. 3 | `V_free_*`, `V_driven_*`, `V_final_*`, `trace_*` |
| Fig. 4 | `coupling_sweep` |
| Fig. 5 | `heterogeneity`, `*_het010` maps |
| Fig. 6 | `junction_kinetics`, `junction_kinetics_window`, `junction_trace_*`, `coupling_sweep` |
| Fig. 7 | `stochastic_trace_*`, `stochastic_profile_Nch015`, `stochastic_lattice_summary`, `stochastic_single_summary`, `stochastic_coupling`, `stochastic_coupling_threshold`, `stochastic_aK` |

Fig. 8 of the paper is a schematic drawn in TikZ. It is not generated from data
and is not part of this repository.

## The model in brief

Full equations, parameter values and numerical details are in
[`docs/MODEL.md`](docs/MODEL.md). The essentials:

- **One manipulated parameter.** The two parameter sets differ only in the
  non-inactivating K⁺ leak `a_K` (0.150 monostable, 0.005 bistable). Everything
  else is identical, `b_Cl = 0.50` included.
- **Write-and-hold protocol.** 800 ms free run from a random lattice, then 600 ms
  with a depolarizing stimulus on the left half and a weak hyperpolarizing one on
  the right half, then 8000 ms with no stimulus. The observable is the
  **retained contrast** `⟨V⟩_left − ⟨V⟩_right` at the end.
- **Headline result.** The monostable lattice forgets the pattern (0.00 mV). The
  bistable lattice keeps it (47.56 mV). With constant instead of voltage-gated
  junctions at the same nominal strength, the bistable lattice also forgets it.

Reference values for every stage are in [`docs/RESULTS.md`](docs/RESULTS.md).

## Citation

If you use this code, please cite the paper above.

## License

MIT. See [`LICENSE`](LICENSE).
