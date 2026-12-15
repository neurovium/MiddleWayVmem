"""
bioelectric_lattice.py -- Python REPLICA of ../julia/bioelectric_lattice.jl.

The Julia implementation is AUTHORITATIVE: every number and figure in the
paper was produced by it, and the reference CSVs in ../results/ are its
output. This module is a mirror for readers without a Julia installation.
It uses the same equations, the same explicit-Euler stepping, the same
protocol, the same stages and the same output file names.

It is *not* bit-identical to Julia:
  * NumPy and Julia use different pseudo-random generators, so a given seed
    does not produce the same initial lattice, heterogeneity draw or noise
    stream.
  * The deterministic stages (fp iv lattice threshold phase coupling
    convergence replicates junction_kinetics) agree with Julia at printed
    precision, because both attractors are strongly contracting.
  * The heterogeneity and stochastic stages agree statistically, not
    replicate by replicate.

To protect the reference results, output goes to ../results_python/
(relative to this file) unless MIDDLEWAY_OUT names another directory.

Usage (from the repository root):
    python python/bioelectric_lattice.py             # all stages
    python python/bioelectric_lattice.py fp lattice  # selected stages

Stages: fp iv lattice threshold phase coupling convergence replicates
        heterogeneity junction_kinetics
        stochastic stochastic_secondary stochastic_convergence
"""
import os
import sys
import numpy as np

OUT = os.path.normpath(os.environ.get(
    "MIDDLEWAY_OUT",
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results_python")))
os.makedirs(OUT, exist_ok=True)

# ----------------------------------------------------------------- parameters
N = 12
Cm, EK, ECl, EL, ECa = 1.0, -90.0, -25.0, -15.0, 60.0
gL0, gCa0, ggj0 = 0.04, 0.015, 0.035
tauCa, Ca0, kCa, taug = 30.0, 0.1, 0.02, 200.0
V0gj = 22.0
dt = 0.4
T1, T2, T3 = 800.0, 600.0, 8000.0        # free / driven / memory-test (ms)
T3_SCAN = 3200.0                          # shorter window for parameter sweeps
IL, IR = 20.0, -3.0                       # stimulus amplitudes (uA cm^-2)

# Numerical positivity guard on the conductances. This is NOT a model
# parameter: it is two orders of magnitude below every equilibrium value
# and is never active during any simulation reported here.
GFLOOR = 0.002

# The two parameter sets differ in a_K ALONE. b_Cl is held fixed, so the
# comparison is a genuine one-factor control on the potassium leak.
MODELS = {
    "monostable": dict(aK=0.150, bK=0.55, aCl=0.10, bCl=0.50),
    "bistable":   dict(aK=0.005, bK=0.55, aCl=0.10, bCl=0.50),
}


# ------------------------------------------------------- conductance targets
def gK_inf(V, Ca, aK, bK):
    return np.maximum(GFLOOR, (aK + bK / (1 + np.exp((V + 45) / 6))) / (1 + 0.2 * Ca))


def gCl_inf(V, Ca, aCl, bCl):
    return np.maximum(GFLOOR, (aCl + bCl / (1 + np.exp(-(V + 35) / 6)))
                      * (1 + 0.4 * Ca / (Ca + 0.3)))


def gCa_of(V):
    return gCa0 / (1 + np.exp(-(V + 18) / 5))


# ------------------------------------------- steady-state (slow-manifold) I-V
def I_ss(V, aK, bK, aCl, bCl):
    """Ionic current with Ca and both conductances set to their steady-state
    targets. This is a steady-state reduction used for locating equilibria,
    not a dynamical adiabatic elimination."""
    ICa = gCa_of(V) * (V - ECa)
    Ca = Ca0 - kCa * tauCa * ICa
    return (gL0 * (V - EL) + gK_inf(V, Ca, aK, bK) * (V - EK)
            + gCl_inf(V, Ca, aCl, bCl) * (V - ECl) + ICa)


def fixed_points(p, lo=-95.0, hi=10.0, n=60001):
    V = np.linspace(lo, hi, n)
    s = np.sign(I_ss(V, **p))
    out = []
    for k in np.nonzero(s[:-1] != s[1:])[0]:
        a, b = V[k], V[k + 1]
        for _ in range(100):
            m = 0.5 * (a + b)
            if np.sign(I_ss(a, **p)) == np.sign(I_ss(m, **p)):
                a = m
            else:
                b = m
        r = 0.5 * (a + b)
        slope = (I_ss(r + 1e-5, **p) - I_ss(r - 1e-5, **p)) / 2e-5
        out.append((r, slope))
    return out


def n_fixed_points(aK, bCl, bK=0.55, aCl=0.10, n=4001):
    """Fast root count for phase-boundary scans."""
    V = np.linspace(-95.0, 10.0, n)
    s = np.sign(I_ss(V, aK, bK, aCl, bCl))
    return int((s[:-1] != s[1:]).sum())


# -------------------------------------- full local Jacobian (V, Ca, gK, gCl)
def local_rhs(y, p):
    V, Ca, gK, gCl = y
    ICa = gCa_of(V) * (V - ECa)
    Iion = gL0 * (V - EL) + gK * (V - EK) + gCl * (V - ECl) + ICa
    return np.array([-Iion / Cm,
                     -kCa * ICa - (Ca - Ca0) / tauCa,
                     (gK_inf(V, Ca, p["aK"], p["bK"]) - gK) / taug,
                     (gCl_inf(V, Ca, p["aCl"], p["bCl"]) - gCl) / taug])


def equilibrium_state(V, p):
    ICa = gCa_of(V) * (V - ECa)
    Ca = Ca0 - kCa * tauCa * ICa
    return np.array([V, Ca,
                     gK_inf(V, Ca, p["aK"], p["bK"]),
                     gCl_inf(V, Ca, p["aCl"], p["bCl"])])


def jacobian(y, p, h=1e-6):
    J = np.zeros((4, 4))
    for j in range(4):
        e = np.zeros(4)
        e[j] = h * max(1.0, abs(y[j]))
        J[:, j] = (local_rhs(y + e, p) - local_rhs(y - e, p)) / (2 * e[j])
    return J


# ---------------------------------------------------------------- simulation
def simulate(p, seeds=(42,), n=N, step=dt, amp=(IL, IR),
             t1=T1, t2=T2, t3=T3, ggj=ggj0, vdep=True, record=False,
             het=None, taugj=0.0):
    """Explicit-Euler lattice integration, vectorised over replicate seeds.
    State arrays have shape (S, n, n); S is the number of seeds.

    het   : None (homogeneous, parameters from p) or a dict of per-cell arrays
            aK, bK, aCl, bCl broadcastable to (S, n, n)  [stage heterogeneity].
    taugj : junctional gating time constant (ms); 0 = instantaneous gate.
            > 0 gives every bond its own conductance relaxing toward g_gj(dV)
            from g_gj0  [stage junction_kinetics].  Bond array gE[ax] holds the
            bond between cell i and i+1 along axis ax (1 or 2)."""
    S = len(seeds)
    V = np.stack([np.full((n, n), -50.0)
                  + 6.0 * np.random.default_rng(s).standard_normal((n, n))
                  for s in seeds])
    gK = np.full((S, n, n), 0.35)
    gCl = np.full((S, n, n), 0.25)
    Ca = np.full((S, n, n), Ca0)
    Iext = np.zeros((S, n, n))
    par = {k: (np.asarray(het[k], float) if het is not None else p[k])
           for k in ("aK", "bK", "aCl", "bCl")}
    kinetic = taugj > 0
    gE = {1: np.full((S, n, n), ggj), 2: np.full((S, n, n), ggj)}
    trace = []
    btrace = []
    gmin = [np.inf, np.inf]
    t = [0.0]

    def gtarget(dV):
        return ggj / (1 + (np.abs(dV) / V0gj) ** 2) if vdep else np.full_like(dV, ggj)

    def run(nsteps):
        nonlocal V, gK, gCl, Ca
        for k in range(nsteps):
            Igap = np.zeros((S, n, n))
            for sh, ax in ((1, 1), (-1, 1), (1, 2), (-1, 2)):   # periodic lattice
                dV = np.roll(V, sh, axis=ax) - V
                if kinetic:
                    # sh=+1: neighbour i-1, bond owned by it (roll gE forward);
                    # sh=-1: neighbour i+1, bond owned by this cell
                    g = np.roll(gE[ax], 1, axis=ax) if sh == 1 else gE[ax]
                else:
                    g = gtarget(dV)
                Igap += g * dV
            if kinetic:
                for ax in (1, 2):
                    dVo = np.roll(V, -1, axis=ax) - V
                    gE[ax] = gE[ax] + step * (gtarget(dVo) - gE[ax]) / taugj
            ICa = gCa_of(V) * (V - ECa)
            Iion = gL0 * (V - EL) + gK * (V - EK) + gCl * (V - ECl) + ICa
            V_new = V + step * (-Iion + Igap + Iext) / Cm
            Ca_new = Ca + step * (-kCa * ICa - (Ca - Ca0) / tauCa)
            gK = np.maximum(gK + step * (gK_inf(V, Ca, par["aK"], par["bK"]) - gK) / taug, GFLOOR)
            gCl = np.maximum(gCl + step * (gCl_inf(V, Ca, par["aCl"], par["bCl"]) - gCl) / taug, GFLOOR)
            V, Ca = V_new, Ca_new
            t[0] += step
            gmin[0] = min(gmin[0], gK.min())
            gmin[1] = min(gmin[1], gCl.min())
            if record and k % 25 == 0:
                trace.append((t[0], V[0, :, :n // 2].mean(), V[0, :, n // 2:].mean()))
                # bonds crossing the two domain walls: axis-2 bonds of columns n/2 and n
                wall = (gE[2][0][:, [n // 2 - 1, n - 1]] if kinetic else
                        gtarget(np.roll(V, -1, axis=2) - V)[0][:, [n // 2 - 1, n - 1]])
                btrace.append((t[0], wall.mean()))

    run(int(round(t1 / step)))
    V_free = V.copy()
    Iext[:, :, :n // 2] = amp[0]
    Iext[:, :, n // 2:] = amp[1]
    run(int(round(t2 / step)))
    V_driven = V.copy()
    Iext[:] = 0.0
    run(int(round(t3 / step)))

    L = V[:, :, :n // 2].mean((1, 2))
    R = V[:, :, n // 2:].mean((1, 2))
    return dict(V_free=V_free, V_driven=V_driven, V_final=V,
                gK_final=gK, gCl_final=gCl, Ca_final=Ca, gE_final=gE,
                L=L, R=R, contrast=L - R,
                contrast_driven=V_driven[:, :, :n // 2].mean((1, 2)) - V_driven[:, :, n // 2:].mean((1, 2)),
                gmin=gmin,
                trace=np.array(trace) if record else None,
                btrace=np.array(btrace) if record else None)


def save(name, arr):
    np.savetxt(os.path.join(OUT, name), np.asarray(arr), delimiter=",")


# ===================================================================== stages
def stage_fp():
    """Equilibria and full four-variable Jacobian spectra."""
    rows = []
    for tag, p in MODELS.items():
        print(f"\n=== {tag}  (aK={p['aK']}, bCl={p['bCl']}) ===")
        for V, slope in fixed_points(p):
            y = equilibrium_state(V, p)
            ev = np.linalg.eigvals(jacobian(y, p))
            ev = ev[np.argsort(-ev.real)]
            kind = "stable" if ev.real.max() < 0 else "SADDLE"
            print(f"   V* = {V:8.3f} mV  dIss/dV = {slope:+.4f}  {kind:6s}  "
                  f"Ca={y[1]:.4f} gK={y[2]:.4f} gCl={y[3]:.4f}")
            print("      eigenvalues (1/ms): "
                  + ", ".join(f"{e.real:+.6f}" for e in ev))
            rows.append([{"monostable": 0, "bistable": 1}[tag], V, slope,
                         y[1], y[2], y[3], *np.sort(ev.real)[::-1]])
    save("fixed_points_jacobian.csv", rows)


def stage_iv():
    Vg = np.linspace(-95, 10, 2101)
    save("iv_curve.csv",
         np.column_stack([Vg] + [I_ss(Vg, **MODELS[t]) for t in MODELS]))


def stage_lattice():
    for tag, p in MODELS.items():
        r = simulate(p, record=True)
        for k in ("V_free", "V_driven", "V_final", "gK_final", "gCl_final", "Ca_final"):
            save(f"{k}_{tag}.csv", r[k][0])
        save(f"trace_{tag}.csv", r["trace"])
        gKL, gKR = r["gK_final"][0, :, :N // 2].mean(), r["gK_final"][0, :, N // 2:].mean()
        gClL, gClR = r["gCl_final"][0, :, :N // 2].mean(), r["gCl_final"][0, :, N // 2:].mean()
        print(f"{tag:11s} L={r['L'][0]:7.2f}  R={r['R'][0]:7.2f}  "
              f"contrast={r['contrast'][0]:6.2f} mV   "
              f"gK {gKL:.4f}/{gKR:.4f}   gCl {gClL:.4f}/{gClR:.4f}")
        print(f"            min gK={r['gmin'][0]:.4f}  min gCl={r['gmin'][1]:.4f}  "
              f"(guard {GFLOOR}, never active)")


def stage_threshold():
    amps = np.arange(4.0, 26.01, 1.0)
    rows = []
    for A in amps:
        c = simulate(MODELS["bistable"], amp=(A, IR), t3=T3_SCAN)["contrast"][0]
        rows.append((A, c))
        print(f"   amp {A:5.1f} -> contrast {c:6.2f} mV")
    save("threshold_scan.csv", rows)


def stage_phase():
    """Saddle-node boundary in the (a_K, b_Cl) plane."""
    aKs = np.linspace(0.0, 0.12, 241)
    bCls = np.linspace(0.30, 1.20, 181)
    grid = np.array([[n_fixed_points(a, b) for a in aKs] for b in bCls])
    save("phase_grid.csv", grid)
    save("phase_axes_aK.csv", aKs)
    save("phase_axes_bCl.csv", bCls)
    crit = []
    for i, b in enumerate(bCls):
        idx = np.nonzero(grid[i] >= 3)[0]
        crit.append((b, aKs[idx.max()] if idx.size else np.nan))
    save("phase_boundary.csv", crit)
    for b in (0.40, 0.50, 0.60, 0.70, 0.90, 1.10):
        j = int(np.argmin(abs(bCls - b)))
        print(f"   bCl={b:.2f}  critical aK* = {crit[j][1]:.4f}")


def stage_coupling():
    """Domain retention vs coupling strength, with and without the
    voltage-dependent gate."""
    gs = np.array([0.010, 0.015, 0.020, 0.025, 0.030, 0.035, 0.045,
                   0.060, 0.080, 0.100, 0.120, 0.140, 0.170, 0.200])
    rows = []
    for g in gs:
        cv = simulate(MODELS["bistable"], ggj=g, vdep=True)["contrast"][0]
        cc = simulate(MODELS["bistable"], ggj=g, vdep=False)["contrast"][0]
        rows.append((g, cv, cc))
        print(f"   g_gj0={g:6.3f}   voltage-dependent {cv:6.2f}   constant {cc:6.2f}")
    save("coupling_sweep.csv", rows)


def stage_convergence():
    rows = []
    for h in (0.4, 0.2, 0.1, 0.05):
        c = simulate(MODELS["bistable"], step=h)["contrast"][0]
        rows.append((0, h, c))
        print(f"   dt={h:5.2f}  contrast={c:8.4f}")
    for n in (12, 16, 24, 32):
        c = simulate(MODELS["bistable"], n=n)["contrast"][0]
        rows.append((1, n, c))
        print(f"   N ={n:4d}   contrast={c:8.4f}")
    save("convergence.csv", rows)


def stage_replicates():
    """24 independent random initial lattices per model."""
    rows = []
    for tag, p in MODELS.items():
        c = simulate(p, seeds=range(24))["contrast"]
        rows.append([{"monostable": 0, "bistable": 1}[tag],
                     c.mean(), c.std(ddof=1), c.min(), c.max()])
        print(f"   {tag:11s} n=24  mean={c.mean():8.4f}  sd={c.std(ddof=1):.2e}  "
              f"range={np.ptp(c):.2e}  retained={(c > 10).sum()}/24")
    save("replicates.csv", rows)


# =====================================================================
# CELL-TO-CELL PARAMETER HETEROGENEITY -- mirror of the Julia stage.
# One factor s = lognormal CV of the per-cell (aK, bK, aCl, bCl); the reference
# initial lattice (seed 42) in every run; 24 draws per condition; gated
# junctions plus constant junctions as the pinning control.
# =====================================================================
HET_SPREADS = (0.0, 0.05, 0.10, 0.20, 0.30, 0.50)
HET_NDRAW = 24
HET_COUPLINGS = ((1, ggj0), (0, ggj0), (0, 0.020))
V_MID = 0.5 * (-75.255 + -27.187)


def draw_het(p, s, rng, n=N, ndraw=HET_NDRAW):
    sig = np.sqrt(np.log1p(s ** 2))
    f = lambda: np.exp(sig * rng.standard_normal((ndraw, n, n)) - sig ** 2 / 2)
    return {k: p[k] * f() for k in ("aK", "bK", "aCl", "bCl")}


def stage_heterogeneity():
    p = MODELS["bistable"]
    rows = []
    cv = lambda x: x.std(ddof=1) / x.mean()
    for s in HET_SPREADS:
        het = draw_het(p, s, np.random.default_rng(500_000 + int(round(1000 * s))))
        fmono = np.array([np.mean([n_fixed_points(het["aK"][d].flat[i], het["bCl"][d].flat[i],
                                                  bK=het["bK"][d].flat[i], aCl=het["aCl"][d].flat[i]) < 3
                                   for i in range(N * N)]) for d in range(HET_NDRAW)])
        for vd, g in HET_COUPLINGS:
            r = simulate(p, seeds=(42,) * HET_NDRAW, het=het, ggj=g, vdep=bool(vd))
            Vf, gKf, gClf = r["V_final"], r["gK_final"], r["gCl_final"]
            Lh, Rh = (slice(None), slice(None), slice(0, N // 2)), (slice(None), slice(None), slice(N // 2, N))
            for d in range(HET_NDRAW):
                VL, VR = Vf[d][:, :N // 2], Vf[d][:, N // 2:]
                gKL, gKR = gKf[d][:, :N // 2], gKf[d][:, N // 2:]
                gClL, gClR = gClf[d][:, :N // 2], gClf[d][:, N // 2:]
                rows.append([s, d + 1, vd, g, r["contrast"][d], r["contrast_driven"][d],
                             float(r["contrast"][d] > 0.5 * 47.5627),
                             (VL > V_MID).mean(), (VR > V_MID).mean(), VL.std(ddof=1), VR.std(ddof=1),
                             gKL.mean(), cv(gKL), gKR.mean(), cv(gKR),
                             gClL.mean(), cv(gClL), gClR.mean(), cv(gClR),
                             cv(het["aK"][d]), cv(het["bK"][d]), cv(het["aCl"][d]), cv(het["bCl"][d]),
                             fmono[d], gKf[d].min(), gClf[d].min()])
            if vd == 1 and s in (0.10, 0.20):        # representative maps, first draw
                tag = f"het{int(round(100 * s)):03d}"
                save(f"V_final_{tag}.csv", Vf[0]); save(f"gK_final_{tag}.csv", gKf[0])
                save(f"gCl_final_{tag}.csv", gClf[0])
                for k in ("aK", "bK", "aCl", "bCl"):
                    save(f"{k}_field_{tag}.csv", het[k][0])
            c = r["contrast"]
            print(f"   s={s:.2f}  {'gated   ' if vd else 'constant'} g={g:.3f}  "
                  f"retain {(c > 0.5 * 47.5627).sum():2d}/{HET_NDRAW}  contrast median {np.median(c):6.2f} "
                  f"[{c.min():6.2f}, {c.max():6.2f}]  mono {fmono.mean():.3f}")
    save("heterogeneity.csv", rows)


# =====================================================================
# JUNCTIONAL GATING KINETICS -- mirror of the Julia stage.
# =====================================================================
TAUGJ_GRID = (0.0, 10.0, 50.0, 200.0, 500.0, 1000.0, 1500.0, 2000.0, 2500.0, 3000.0, 4000.0, 5000.0, 10000.0)
GGJ_GRID = (0.010, 0.015, 0.020, 0.025, 0.030, 0.035, 0.045,
            0.060, 0.080, 0.100, 0.120, 0.140, 0.170, 0.200)


def stage_junction_kinetics():
    p = MODELS["bistable"]
    rows = []
    for tau in TAUGJ_GRID:
        r = simulate(p, taugj=tau)
        rl = simulate(p, taugj=tau, t3=4 * T3)
        gE2 = r["gE_final"][2][0]
        wall = gE2[:, [N // 2 - 1, N - 1]].mean()
        bulk = gE2[:, [0, N // 2]].mean()
        print(f"   tau_gj={tau:6.0f} ms  written {r['contrast_driven'][0]:6.2f}  retained(8 s) "
              f"{r['contrast'][0]:6.2f}  (32 s) {rl['contrast'][0]:6.2f}  bond g wall/bulk {wall:.4f}/{bulk:.4f}")
        rows.append([tau, r["contrast"][0], r["contrast_driven"][0], rl["contrast"][0], wall, bulk])
    save("junction_kinetics.csv", rows)
    for tau in (0.0, 1000.0, 2000.0, 5000.0):
        r = simulate(p, taugj=tau, record=True)
        save(f"junction_trace_tau{int(round(tau)):05d}.csv", np.column_stack([r["trace"], r["btrace"][:, 1]]))
    r = simulate(p, vdep=False, record=True)
    save("junction_trace_constant.csv", np.column_stack([r["trace"], r["btrace"][:, 1]]))
    rows = []
    for g in GGJ_GRID:
        c0 = simulate(p, ggj=g)["contrast"][0]
        c1 = simulate(p, ggj=g, taugj=1000.0)["contrast"][0]
        c5 = simulate(p, ggj=g, taugj=5000.0)["contrast"][0]
        print(f"   g_gj0={g:6.3f}   tau_gj=0 {c0:6.2f}   1 s {c1:6.2f}   5 s {c5:6.2f}")
        rows.append([g, c0, c1, c5])
    save("junction_kinetics_window.csv", rows)
    rows = []
    for h in (0.4, 0.2, 0.1, 0.05):
        r = simulate(p, taugj=5000.0, step=h)
        print(f"   dt={h:.2f}  tau_gj=5 s  written {r['contrast_driven'][0]:.4f}  retained {r['contrast'][0]:.4f}")
        rows.append([h, r["contrast_driven"][0], r["contrast"][0]])
    save("junction_kinetics_dt.csv", rows)


# =====================================================================
# STOCHASTIC GATING -- mirror of the Julia block of the same name.
# Fast Ornstein-Uhlenbeck fluctuation xi_s of each regulated conductance,
# Var(xi_s) = gamma * g_s, correlation time TAU_C; membrane current uses
# g_s + xi_s (clamped at zero, clamp frequency tracked).  gamma is reported
# as N_ch = G_REF / gamma.  Slow variables gK, gCl, Ca are unaffected.
# =====================================================================
G_REF, TAU_C, DT_STO = 0.5, 2.0, 0.1
NREP_STO, TMAX_STO = 24, 200_000.0
NCH_GRID = (4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 16.0, 17.0, 18.0, 20.0, 25.0, 30.0)
NCH_SEC = 12.0


def nch_to_gamma(nch):
    return G_REF / nch


def written_state(p, n=N, ggj=ggj0, vdep=True):
    r = simulate(p, n=n, ggj=ggj, vdep=vdep)
    return dict(V=r["V_final"][0], gK=r["gK_final"][0], gCl=r["gCl_final"][0],
                Ca=r["Ca_final"][0], contrast=float(r["contrast"][0]))


def run_noisy(p, init, n, gamma, seeds, tmax, thresh, step=DT_STO, ggj=ggj0,
              vdep=True, tau_c=TAU_C, record_every=10.0, record_profile=False):
    """Memory-phase run from `init` with gating noise, vectorised over seeds.
    Returns lifetimes (nan = censored), clamp fractions, trace of the first
    replicate and (optionally) its per-column depolarised-cell profile."""
    S = len(seeds)
    rng = np.random.default_rng(seeds)          # one generator, seeded by the tuple
    V = np.repeat(init["V"][None], S, 0).copy()
    gK = np.repeat(init["gK"][None], S, 0).copy()
    gCl = np.repeat(init["gCl"][None], S, 0).copy()
    Ca = np.repeat(init["Ca"][None], S, 0).copy()
    xiK = np.zeros_like(V); xiCl = np.zeros_like(V)
    ou_decay = np.exp(-step / tau_c); ou_amp = np.sqrt(gamma * (1 - ou_decay ** 2))  # exact OU step
    lifetime = np.full(S, np.nan); alive = np.ones(S, bool)
    nclamp = 0; nsteps = 0
    trace, profile = [], []
    rec_k = max(1, int(round(record_every / step)))
    t, k = 0.0, 0
    while t < tmax and alive.any():
        xiK = ou_decay * xiK + ou_amp * np.sqrt(gK) * rng.standard_normal(V.shape)
        xiCl = ou_decay * xiCl + ou_amp * np.sqrt(gCl) * rng.standard_normal(V.shape)
        geK, geCl = gK + xiK, gCl + xiCl
        nclamp += int((geK < 0).sum() + (geCl < 0).sum())
        geK = np.maximum(geK, 0.0); geCl = np.maximum(geCl, 0.0)
        Igap = np.zeros_like(V)
        for sh, ax in ((1, 1), (-1, 1), (1, 2), (-1, 2)):
            dV = np.roll(V, sh, axis=ax) - V
            g = ggj / (1 + (np.abs(dV) / V0gj) ** 2) if vdep else ggj
            Igap += g * dV
        ICa = gCa_of(V) * (V - ECa)
        Iion = gL0 * (V - EL) + geK * (V - EK) + geCl * (V - ECl) + ICa
        V_new = V + step * (-Iion + Igap) / Cm
        Ca_new = Ca + step * (-kCa * ICa - (Ca - Ca0) / tauCa)
        gK = np.maximum(gK + step * (gK_inf(V, Ca, p["aK"], p["bK"]) - gK) / taug, GFLOOR)
        gCl = np.maximum(gCl + step * (gCl_inf(V, Ca, p["aCl"], p["bCl"]) - gCl) / taug, GFLOOR)
        V, Ca = V_new, Ca_new
        t += step; k += 1; nsteps += 1
        if k % rec_k == 0:
            c = V[:, :, :n // 2].mean((1, 2)) - V[:, :, n // 2:].mean((1, 2))
            trace.append((t, c[0]))
            if record_profile:
                profile.append(np.concatenate([[t], (V[0] > -50.0).sum(0)]))
            newly = alive & (c < thresh)
            lifetime[newly] = t
            alive &= ~newly
    return dict(lifetime=lifetime, censored=np.isnan(lifetime),
                clamp_fraction=nclamp / (2 * S * n * n * nsteps),
                trace=np.array(trace), profile=np.array(profile) if record_profile else None)


def single_cell_escape(p, gamma, seeds, tmax, vcross=-55.0, step=DT_STO, tau_c=TAU_C):
    """Isolated cell at the depolarised equilibrium; first passage below vcross."""
    S = len(seeds)
    rng = np.random.default_rng(seeds)
    y = equilibrium_state(-27.187, p)
    V = np.full(S, y[0]); Ca = np.full(S, y[1]); gK = np.full(S, y[2]); gCl = np.full(S, y[3])
    xiK = np.zeros(S); xiCl = np.zeros(S)
    ou_decay = np.exp(-step / tau_c); ou_amp = np.sqrt(gamma * (1 - ou_decay ** 2))
    lifetime = np.full(S, np.nan); alive = np.ones(S, bool)
    t = 0.0
    while t < tmax and alive.any():
        xiK = ou_decay * xiK + ou_amp * np.sqrt(gK) * rng.standard_normal(S)
        xiCl = ou_decay * xiCl + ou_amp * np.sqrt(gCl) * rng.standard_normal(S)
        geK, geCl = np.maximum(gK + xiK, 0.0), np.maximum(gCl + xiCl, 0.0)
        ICa = gCa_of(V) * (V - ECa)
        Iion = gL0 * (V - EL) + geK * (V - EK) + geCl * (V - ECl) + ICa
        V_new = V + step * (-Iion / Cm)
        Ca_new = Ca + step * (-kCa * ICa - (Ca - Ca0) / tauCa)
        gK = np.maximum(gK + step * (gK_inf(V, Ca, p["aK"], p["bK"]) - gK) / taug, GFLOOR)
        gCl = np.maximum(gCl + step * (gCl_inf(V, Ca, p["aCl"], p["bCl"]) - gCl) / taug, GFLOOR)
        V, Ca = V_new, Ca_new
        t += step
        newly = alive & (V < vcross)
        lifetime[newly] = t
        alive &= ~newly
    return dict(lifetime=lifetime, censored=np.isnan(lifetime))


def lifetime_mle(lifetimes, censored, tmax):
    """Exponential MLE with right censoring; 95% CI via Wilson-Hilferty."""
    at_risk = float(np.where(censored, tmax, lifetimes).sum())
    d = int((~censored).sum())
    if d == 0:
        return dict(tau=np.inf, lo=at_risk / 3.0, hi=np.inf, events=0, at_risk=at_risk)
    chi2q = lambda df, q: df * (1 - 2 / (9 * df) + q * np.sqrt(2 / (9 * df))) ** 3
    return dict(tau=at_risk / d, lo=2 * at_risk / chi2q(2 * d + 2, 1.959964),
                hi=2 * at_risk / chi2q(2 * d, -1.959964), events=d, at_risk=at_risk)


def summarise(nch, g, lt, cs, tmax, clamp):
    m = lifetime_mle(lt, cs, tmax)
    lc = np.where(cs, tmax, lt)
    ev = ~cs
    # median over ALL replicates with censored entries at tmax (equals the
    # Kaplan-Meier median when more than half died); matches the Julia code
    med = np.median(lc) if ev.sum() > len(lt) // 2 else np.nan
    mu = lt.mean() if ev.all() else np.nan
    sd = lt.std(ddof=1) if ev.all() else np.nan
    return [nch, g, m["events"], m["at_risk"], m["tau"], m["lo"], m["hi"],
            1 - m["events"] / len(lt), med, mu, sd, lc.min(), lc.max(), clamp]


def sweep_lattice(p, init, n, nchs, tmax=TMAX_STO, ggj=ggj0, vdep=True, step=DT_STO, label=""):
    thresh = 0.5 * init["contrast"]
    rows, summ = [], []
    for nch in nchs:
        g = nch_to_gamma(nch)
        seeds = [1000 * int(round(nch)) + r for r in range(1, NREP_STO + 1)]
        r = run_noisy(p, init, n, g, seeds, tmax, thresh, step=step, ggj=ggj, vdep=vdep)
        lt, cs = r["lifetime"], r["censored"]
        row = summarise(nch, g, lt, cs, tmax, r["clamp_fraction"])
        print(f"   {label:12s} N_ch={nch:5.0f}  events={row[2]:2d}/{NREP_STO}  "
              f"median={row[8]:9.0f} ms  range=[{row[11]:.0f}, {row[12]:.0f}]  clamp={row[13]:.3f}")
        for i in range(NREP_STO):
            rows.append([nch, g, i + 1, tmax if cs[i] else lt[i], float(cs[i]), r["clamp_fraction"]])
        summ.append(row)
    return np.array(rows), np.array(summ)


def stage_stochastic():
    p = MODELS["bistable"]
    init = written_state(p)
    print(f"   deterministic written state: contrast {init['contrast']:.4f} mV")
    rows, summ = sweep_lattice(p, init, N, NCH_GRID, label="lattice")
    save("stochastic_lattice_reps.csv", rows)
    save("stochastic_lattice_summary.csv", summ)
    tmax1 = 600_000.0
    rows, summ = [], []
    for nch in NCH_GRID:
        g = nch_to_gamma(nch)
        seeds = [7_000_000 + 1000 * int(round(nch)) + r for r in range(1, NREP_STO + 1)]
        r = single_cell_escape(p, g, seeds, tmax1)
        lt, cs = r["lifetime"], r["censored"]
        row = summarise(nch, g, lt, cs, tmax1, np.nan)
        print(f"   single       N_ch={nch:5.0f}  events={row[2]:2d}/{NREP_STO}  tau_MLE={row[4]:10.0f} ms")
        for i in range(NREP_STO):
            rows.append([nch, g, i + 1, tmax1 if cs[i] else lt[i], float(cs[i])])
        summ.append(row)
    save("stochastic_single_reps.csv", np.array(rows))
    save("stochastic_single_summary.csv", np.array(summ))
    for nch in (6.0, 10.0, 15.0, 25.0):
        r = run_noisy(p, init, N, nch_to_gamma(nch), [99], TMAX_STO, -np.inf,
                      record_every=20.0, record_profile=True)
        save(f"stochastic_trace_Nch{int(nch):03d}.csv", r["trace"])
        save(f"stochastic_profile_Nch{int(nch):03d}.csv", r["profile"])


def stage_stochastic_secondary():
    p = MODELS["bistable"]
    rows = []
    for g, vd in ((0.0, 1), (0.010, 1), (0.020, 1), (0.035, 1), (0.060, 1), (0.090, 1),
                  (0.010, 0), (0.015, 0)):
        init = written_state(p, ggj=g, vdep=bool(vd))
        if init["contrast"] < 10:
            print(f"   g_gj0={g} vdep={vd}: no deterministic domain, skipped"); continue
        _, s = sweep_lattice(p, init, N, (NCH_SEC,), ggj=g, vdep=bool(vd), label=f"ggj={g:.3f} v{vd}")
        rows.append([g, float(vd)] + list(s[0]))
    save("stochastic_coupling.csv", np.array(rows))
    rows = []
    for g, grid in ((0.010, (12.0, 15.0, 17.0, 20.0, 25.0)),
                    (0.090, (12.0, 15.0, 17.0, 20.0, 25.0, 35.0, 50.0, 70.0))):
        init = written_state(p, ggj=g)
        _, s = sweep_lattice(p, init, N, grid, ggj=g, label=f"ggj={g:.3f}")
        rows += [[g] + list(r) for r in s]
    save("stochastic_coupling_threshold.csv", np.array(rows))
    rows = []
    for aK in (0.0025, 0.005, 0.0075, 0.010, 0.0125):
        q = dict(p, aK=aK)
        init = written_state(q)
        if init["contrast"] < 10:
            print(f"   aK={aK}: no deterministic domain, skipped"); continue
        _, s = sweep_lattice(q, init, N, (NCH_SEC,), label=f"aK={aK:.4f}")
        rows.append([aK] + list(s[0]))
    save("stochastic_aK.csv", np.array(rows))
    rows = []
    for m in (8, 12, 16, 24):
        init = written_state(p, n=m)
        _, s = sweep_lattice(p, init, m, (NCH_SEC,), label=f"N={m}")
        rows.append([float(m)] + list(s[0]))
    save("stochastic_size.csv", np.array(rows))


def stage_stochastic_convergence():
    p = MODELS["bistable"]
    init = written_state(p)
    rows = []
    for h in (0.2, 0.1, 0.05, 0.025):
        _, s = sweep_lattice(p, init, N, (NCH_SEC,), step=h, label=f"dt={h:.2f}")
        rows.append([h] + list(s[0]))
    save("stochastic_dt_check.csv", np.array(rows))


STAGES = dict(fp=stage_fp, iv=stage_iv, lattice=stage_lattice,
              threshold=stage_threshold, phase=stage_phase,
              coupling=stage_coupling, convergence=stage_convergence,
              replicates=stage_replicates,
              heterogeneity=stage_heterogeneity,
              junction_kinetics=stage_junction_kinetics,
              stochastic=stage_stochastic,
              stochastic_secondary=stage_stochastic_secondary,
              stochastic_convergence=stage_stochastic_convergence)

if __name__ == "__main__":
    for name in (sys.argv[1:] or list(STAGES)):
        print(f"\n---------- {name} ----------")
        STAGES[name]()
    print(f"\nresults in {OUT}/")
