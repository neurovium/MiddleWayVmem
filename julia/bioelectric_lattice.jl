# ================================================================
# Bioelectric lattice model -- AUTHORITATIVE IMPLEMENTATION
#
# Simulation code for N. Dehghani, "The Middle Way in Cellular
# Information Processing: Bioelectric Patterns as a Mesoscopic
# Computational Layer". Pure Base Julia (standard library only).
#
# Every number and figure in the paper comes from this file. The Python
# implementation in ../python/ is a numerically equivalent mirror.
#
# Two parameter sets are run. They differ in a_K ALONE; b_Cl is held
# fixed at 0.50 in both, so the comparison is a one-factor control on the
# non-inactivating potassium leak:
#
#   :monostable  a_K = 0.150  -- single fixed point, no pattern memory
#   :bistable    a_K = 0.005  -- saddle-node present, pattern retained
#
# Stages (run in this order when no stage is named):
#   deterministic : fp iv lattice threshold phase coupling convergence replicates
#   extensions    : heterogeneity junction_kinetics
#   stochastic    : stochastic stochastic_secondary stochastic_convergence
#
# Output: CSVs in ../results/ (relative to this file), or in the directory
# named by the environment variable MIDDLEWAY_OUT if it is set.
#
# Usage (from the repository root):
#   julia --project=julia -t auto julia/bioelectric_lattice.jl              # all stages
#   julia --project=julia -t auto julia/bioelectric_lattice.jl fp lattice   # selected stages
# ================================================================

using Random, DelimitedFiles, Printf, Statistics, LinearAlgebra

const OUT = normpath(get(ENV, "MIDDLEWAY_OUT", joinpath(@__DIR__, "..", "results")))
isdir(OUT) || mkpath(OUT)

# ---------------- lattice indexing ----------------
const N       = 12
const n_cells = N * N

# Column-major linear index, so that reshape(x, N, N)[i, j] == x[lin(i,j)].
@inline lin(i, j) = (j - 1) * N + i
@inline nb(i, j)  = ((mod1(i - 1, N), j), (mod1(i + 1, N), j),
                     (i, mod1(j - 1, N)), (i, mod1(j + 1, N)))   # periodic

# ---------------- parameters ----------------
const Cm, EK, ECl, EL, ECa = 1.0, -90.0, -25.0, -15.0, 60.0
const gL0, gCa0, ggj0      = 0.04, 0.015, 0.035
const V0gj                 = 22.0                    # gap-junction half-width, mV
const τCa, Ca0, kCa, τg    = 30.0, 0.1, 0.02, 200.0
const dt                   = 0.4                     # ms
const T1, T2, T3           = 800.0, 600.0, 8000.0    # free / driven / memory-test
const T3_SCAN              = 3200.0                  # shorter window for sweeps
const IL, IR               = 20.0, -3.0              # stimulus, µA cm^-2

# Numerical positivity guard on the conductances. NOT a model parameter:
# two orders of magnitude below every equilibrium value, and never active
# in any simulation reported here (verified in stage `lattice`).
const GFLOOR = 0.002

@inline gap_g(dV, g) = g / (1 + (abs(dV) / V0gj)^2)

# Conductance targets. Each channel type is up-regulated in the voltage
# regime where its own reversal potential reinforces the local deviation:
# gK when hyperpolarised (E_K = -90), gCl when depolarised (E_Cl = -25).
@inline gK_inf(V, Ca, aK, bK) =
    max(GFLOOR, (aK + bK / (1 + exp((V + 45) / 6))) / (1 + 0.2Ca))
@inline gCl_inf(V, Ca, aCl, bCl) =
    max(GFLOOR, (aCl + bCl / (1 + exp(-(V + 35) / 6))) * (1 + 0.4Ca / (Ca + 0.3)))
@inline gCa_of(V) = gCa0 / (1 + exp(-(V + 18) / 5))

# ---------------- steady-state reduction and its roots ----------------
# Ionic current with Ca and both conductances set to their steady-state
# targets. This is a steady-state reduction used to locate equilibria,
# not a dynamical adiabatic elimination.
function I_ss(V, p)
    ICa = gCa_of(V) * (V - ECa)
    Ca  = Ca0 - kCa * τCa * ICa
    return gL0 * (V - EL) + gK_inf(V, Ca, p.aK, p.bK) * (V - EK) +
           gCl_inf(V, Ca, p.aCl, p.bCl) * (V - ECl) + ICa
end

function fixed_points(p; lo = -95.0, hi = 10.0, n = 60_001)
    Vs = range(lo, hi; length = n)
    out = Tuple{Float64,Float64}[]
    for k in 1:(n - 1)
        a, b = Vs[k], Vs[k + 1]
        sign(I_ss(a, p)) == sign(I_ss(b, p)) && continue
        for _ in 1:100
            m = (a + b) / 2
            sign(I_ss(a, p)) == sign(I_ss(m, p)) ? (a = m) : (b = m)
        end
        r = (a + b) / 2
        push!(out, (r, (I_ss(r + 1e-5, p) - I_ss(r - 1e-5, p)) / 2e-5))
    end
    return out
end

function n_fixed_points(aK, bCl; bK = 0.55, aCl = 0.10, n = 4001)
    p = (aK = aK, bK = bK, aCl = aCl, bCl = bCl)
    Vs = range(-95.0, 10.0; length = n)
    c = 0
    prev = sign(I_ss(Vs[1], p))
    for k in 2:n
        s = sign(I_ss(Vs[k], p))
        s != prev && (c += 1)
        prev = s
    end
    return c
end

# ---------------- full local Jacobian (V, Ca, gK, gCl) ----------------
function local_rhs(y, p)
    V, Ca, gK, gCl = y
    ICa  = gCa_of(V) * (V - ECa)
    Iion = gL0 * (V - EL) + gK * (V - EK) + gCl * (V - ECl) + ICa
    return [-Iion / Cm,
            -kCa * ICa - (Ca - Ca0) / τCa,
            (gK_inf(V, Ca, p.aK, p.bK) - gK) / τg,
            (gCl_inf(V, Ca, p.aCl, p.bCl) - gCl) / τg]
end

function equilibrium_state(V, p)
    ICa = gCa_of(V) * (V - ECa)
    Ca  = Ca0 - kCa * τCa * ICa
    return [V, Ca, gK_inf(V, Ca, p.aK, p.bK), gCl_inf(V, Ca, p.aCl, p.bCl)]
end

function jacobian(y, p; h = 1e-6)
    J = zeros(4, 4)
    for j in 1:4
        e = zeros(4); e[j] = h * max(1.0, abs(y[j]))
        J[:, j] = (local_rhs(y + e, p) - local_rhs(y - e, p)) / (2e[j])
    end
    return J
end

# ---------------- simulation ----------------
# `het`   : nothing (homogeneous lattice, parameters from `p`) or a NamedTuple of
#           per-cell vectors (aK, bK, aCl, bCl) of length n*n (stage `heterogeneity`).
# `taugj` : junctional gating time constant in ms.  0 (default) is the
#           instantaneous gate g_gj(dV); > 0 gives every bond its own
#           state g_e relaxing as  taugj dg_e/dt = g_gj(dV_e) - g_e  from g_gj0
#           (stage `junction_kinetics`).  With both defaults the code path is
#           the homogeneous, instantaneous-gate model of the main text.
function simulate(p; seed = 42, n = N, step = dt, amp = (IL, IR),
                  t1 = T1, t2 = T2, t3 = T3, ggj = ggj0,
                  vdep = true, record = false, het = nothing, taugj = 0.0)
    Random.seed!(seed)
    nc  = n * n
    ind(i, j) = (j - 1) * n + i
    neigh(i, j) = ((mod1(i - 1, n), j), (mod1(i + 1, n), j),
                   (i, mod1(j - 1, n)), (i, mod1(j + 1, n)))

    V   = fill(-50.0, nc) .+ 6.0 .* randn(nc)
    gK  = fill(0.35, nc); gCl = fill(0.25, nc); Ca = fill(Ca0, nc)
    Iext = zeros(nc)
    dV = zero(V); dgK = zero(V); dgCl = zero(V); dCa = zero(V)
    trace = Vector{NTuple{3,Float64}}()
    btrace = Vector{NTuple{2,Float64}}()      # (t, mean conductance of wall bonds)
    gmin = [Inf, Inf]

    # per-cell parameter fields (scalars broadcast when homogeneous)
    aK  = het === nothing ? fill(p.aK, nc)  : collect(Float64, het.aK)
    bK  = het === nothing ? fill(p.bK, nc)  : collect(Float64, het.bK)
    aCl = het === nothing ? fill(p.aCl, nc) : collect(Float64, het.aCl)
    bCl = het === nothing ? fill(p.bCl, nc) : collect(Float64, het.bCl)
    @assert length(aK) == nc && length(bK) == nc && length(aCl) == nc && length(bCl) == nc

    # bond conductance state for finite junctional kinetics.  Bond e=1 of cell
    # (i,j) joins it to (i+1,j); bond e=2 joins it to (i,j+1).  In neigh order
    # the four bonds of a cell are (1, i-1), (1, self), (2, j-1), (2, self).
    kinetic = taugj > 0
    gE  = fill(ggj, 2, nc); dgE = zeros(2, nc)

    left  = [ind(i, j) for i in 1:n, j in 1:(n ÷ 2)][:]
    right = [ind(i, j) for i in 1:n, j in (n ÷ 2 + 1):n][:]

    function step!()
        @inbounds for j in 1:n, i in 1:n
            idx  = ind(i, j)
            Igap = 0.0
            if kinetic
                nb = neigh(i, j)
                for k in 1:4
                    nidx = ind(nb[k]...)
                    d    = V[nidx] - V[idx]
                    e    = k <= 2 ? 1 : 2
                    own  = (k == 2 || k == 4) ? idx : nidx
                    Igap += gE[e, own] * d
                    if own == idx      # this cell integrates its own two bonds
                        dgE[e, idx] = ((vdep ? gap_g(d, ggj) : ggj) - gE[e, idx]) / taugj
                    end
                end
            else
                for (ni, nj) in neigh(i, j)
                    d = V[ind(ni, nj)] - V[idx]
                    Igap += (vdep ? gap_g(d, ggj) : ggj) * d
                end
            end
            ICa  = gCa_of(V[idx]) * (V[idx] - ECa)
            Iion = gL0 * (V[idx] - EL) + gK[idx] * (V[idx] - EK) +
                   gCl[idx] * (V[idx] - ECl) + ICa
            dV[idx]   = (-Iion + Igap + Iext[idx]) / Cm
            dCa[idx]  = -kCa * ICa - (Ca[idx] - Ca0) / τCa
            dgK[idx]  = (gK_inf(V[idx], Ca[idx], aK[idx], bK[idx]) - gK[idx]) / τg
            dgCl[idx] = (gCl_inf(V[idx], Ca[idx], aCl[idx], bCl[idx]) - gCl[idx]) / τg
        end
        @. V += step * dV;  @. Ca  += step * dCa
        @. gK += step * dgK; @. gCl += step * dgCl
        @. gK = max(gK, GFLOOR); @. gCl = max(gCl, GFLOOR)
        kinetic && (@. gE += step * dgE)
        gmin[1] = min(gmin[1], minimum(gK)); gmin[2] = min(gmin[2], minimum(gCl))
    end

    t = 0.0
    snap() = (t, mean(@view V[left]), mean(@view V[right]))
    # bonds crossing the two domain walls (e=2 bonds of columns n/2 and n)
    wallb = [(ind(i, j), ind(i, mod1(j + 1, n))) for j in (n ÷ 2, n) for i in 1:n]
    bsnap() = (t, mean(kinetic ? gE[2, c] : (vdep ? gap_g(V[nb] - V[c], ggj) : ggj)
                       for (c, nb) in wallb))

    for k in 1:round(Int, t1 / step)
        step!(); t += step
        (record && k % 25 == 0) && (push!(trace, snap()); push!(btrace, bsnap()))
    end
    V_free = copy(V)

    Iext[left] .= amp[1];  Iext[right] .= amp[2]
    for k in 1:round(Int, t2 / step)
        step!(); t += step
        (record && k % 25 == 0) && (push!(trace, snap()); push!(btrace, bsnap()))
    end
    V_driven = copy(V)

    fill!(Iext, 0.0)
    for k in 1:round(Int, t3 / step)
        step!(); t += step
        (record && k % 25 == 0) && (push!(trace, snap()); push!(btrace, bsnap()))
    end

    L = mean(V[left]); R = mean(V[right])
    return (V_free = V_free, V_driven = V_driven, V_final = copy(V),
            gK_final = copy(gK), gCl_final = copy(gCl), Ca_final = copy(Ca),
            gE_final = copy(gE), trace = trace, btrace = btrace, left = left, right = right,
            L = L, R = R, contrast = L - R,
            contrast_driven = mean(V_driven[left]) - mean(V_driven[right]),
            gmin = gmin, n = n)
end

savegrid(name, x, n = N) = open(joinpath(OUT, name), "w") do io
    writedlm(io, reshape(x, n, n), ',')
end
savemat(name, M) = open(joinpath(OUT, name), "w") do io
    writedlm(io, M, ',')
end


# ================================================================
# STOCHASTIC GATING (finite channel numbers)
#
# Finite channel numbers make the instantaneous conductance of each
# regulated population fluctuate about its mean-field value g_s.  Under a
# diffusion approximation of binomial open-channel statistics the
# fluctuation xi_s is a stationary Ornstein-Uhlenbeck process with
#
#     Var(xi_s) = gamma * g_s ,          gamma = unitary conductance density
#                                                (mS cm^-2 per open channel)
#     correlation time tau_c              (channel flicker, ms)
#
# and the membrane current uses g_s + xi_s.  gamma is reported through
#     N_ch = G_REF / gamma
# the number of open channels a cell needs to realise the model's
# characteristic conductance G_REF = 0.5 mS cm^-2.  The slow (expression-
# level) variables gK, gCl and Ca are unaffected; the background and
# calcium conductances, an order of magnitude smaller, stay deterministic.
# The effective conductance is clamped at zero; how often the clamp acts
# is tracked and reported, never tuned (same discipline as GFLOOR).
# ================================================================
const G_REF   = 0.5       # mS cm^-2, conductance scale defining N_ch
const TAU_C   = 2.0       # ms, gating correlation time
const DT_STO  = 0.1       # ms, step for stochastic runs (dt/tau_c = 0.05)
nch_to_gamma(nch) = G_REF / nch

# Memory-phase run from a supplied lattice state with gating noise.
# Returns (lifetime_ms, censored::Bool, clamp_fraction, trace)
# lifetime = first time the half-lattice contrast falls below `thresh`.
function run_noisy(p, init; n, gamma, rng, tmax, thresh,
                   step = DT_STO, ggj = ggj0, vdep = true, tau_c = TAU_C,
                   record_every = 10.0, record_profile = false, vdepol = -50.0)
    nc = n * n
    ind(i, j) = (j - 1) * n + i
    neigh(i, j) = ((mod1(i - 1, n), j), (mod1(i + 1, n), j),
                   (i, mod1(j - 1, n)), (i, mod1(j + 1, n)))
    V, gK, gCl, Ca = copy(init.V), copy(init.gK), copy(init.gCl), copy(init.Ca)
    xiK = zeros(nc); xiCl = zeros(nc)
    dV = zero(V); dgK = zero(V); dgCl = zero(V); dCa = zero(V)
    left  = [ind(i, j) for i in 1:n, j in 1:(n ÷ 2)][:]
    right = [ind(i, j) for i in 1:n, j in (n ÷ 2 + 1):n][:]
    # exact Ornstein-Uhlenbeck update over one step: no discretisation bias
    # in the noise; the only step-size error left is the Euler one.
    ou_decay = exp(-step / tau_c)
    ou_amp   = sqrt(gamma * (1 - ou_decay^2))
    nclamp = 0; nsteps = 0
    trace = Vector{NTuple{2,Float64}}()
    profile = Vector{Vector{Float64}}()     # t, then #depolarised cells per column
    rec_k = max(1, round(Int, record_every / step))
    t = 0.0; k = 0
    lifetime = NaN
    while t < tmax
        # OU update of the gating fluctuations (variance target gamma * g)
        @inbounds for idx in 1:nc
            xiK[idx]  = ou_decay * xiK[idx]  + ou_amp * sqrt(gK[idx])  * randn(rng)
            xiCl[idx] = ou_decay * xiCl[idx] + ou_amp * sqrt(gCl[idx]) * randn(rng)
        end
        @inbounds for j in 1:n, i in 1:n
            idx  = ind(i, j)
            Igap = 0.0
            for (ni, nj) in neigh(i, j)
                d = V[ind(ni, nj)] - V[idx]
                Igap += (vdep ? gap_g(d, ggj) : ggj) * d
            end
            geK  = gK[idx]  + xiK[idx]
            geCl = gCl[idx] + xiCl[idx]
            if geK < 0.0;  geK  = 0.0; nclamp += 1; end
            if geCl < 0.0; geCl = 0.0; nclamp += 1; end
            ICa  = gCa_of(V[idx]) * (V[idx] - ECa)
            Iion = gL0 * (V[idx] - EL) + geK * (V[idx] - EK) +
                   geCl * (V[idx] - ECl) + ICa
            dV[idx]   = (-Iion + Igap) / Cm
            dCa[idx]  = -kCa * ICa - (Ca[idx] - Ca0) / τCa
            dgK[idx]  = (gK_inf(V[idx], Ca[idx], p.aK, p.bK) - gK[idx]) / τg
            dgCl[idx] = (gCl_inf(V[idx], Ca[idx], p.aCl, p.bCl) - gCl[idx]) / τg
        end
        @. V += step * dV;  @. Ca  += step * dCa
        @. gK += step * dgK; @. gCl += step * dgCl
        @. gK = max(gK, GFLOOR); @. gCl = max(gCl, GFLOOR)
        t += step; k += 1; nsteps += 1
        if k % rec_k == 0
            c = mean(@view V[left]) - mean(@view V[right])
            push!(trace, (t, c))
            record_profile && push!(profile,
                vcat(t, [count(>(vdepol), @view V[ind.(1:n, j)]) for j in 1:n]))
            if c < thresh
                lifetime = t
                break
            end
        end
    end
    return (lifetime = lifetime, censored = isnan(lifetime),
            clamp_fraction = nclamp / (2 * nc * nsteps), trace = trace,
            profile = profile, V = V, gK = gK, gCl = gCl, Ca = Ca)
end

# Single isolated cell started at the depolarised equilibrium; first-passage
# time to the hyperpolarised basin (V below `vcross`).
function single_cell_escape(p; gamma, rng, tmax, vcross = -55.0,
                            step = DT_STO, tau_c = TAU_C)
    y = equilibrium_state(-27.187, p)
    V, Ca, gK, gCl = y
    xiK = 0.0; xiCl = 0.0
    ou_decay = exp(-step / tau_c); ou_amp = sqrt(gamma * (1 - ou_decay^2))
    t = 0.0
    while t < tmax
        xiK  = ou_decay * xiK  + ou_amp * sqrt(gK)  * randn(rng)
        xiCl = ou_decay * xiCl + ou_amp * sqrt(gCl) * randn(rng)
        geK = max(0.0, gK + xiK); geCl = max(0.0, gCl + xiCl)
        ICa  = gCa_of(V) * (V - ECa)
        Iion = gL0 * (V - EL) + geK * (V - EK) + geCl * (V - ECl) + ICa
        V   += step * (-Iion / Cm)
        Ca  += step * (-kCa * ICa - (Ca - Ca0) / τCa)
        gK  += step * (gK_inf(V, Ca, p.aK, p.bK) - gK) / τg
        gCl += step * (gCl_inf(V, Ca, p.aCl, p.bCl) - gCl) / τg
        gK = max(gK, GFLOOR); gCl = max(gCl, GFLOOR)
        t += step
        V < vcross && return (lifetime = t, censored = false)
    end
    return (lifetime = NaN, censored = true)
end

# Exponential-lifetime MLE with right censoring: tau = time at risk / events.
# 95% CI from the chi-square distribution of 2*events*tau/tau_true, via the
# Wilson-Hilferty normal approximation (pure Base, no Distributions.jl).
function lifetime_mle(lifetimes, censored, tmax)
    at_risk = sum(censored[i] ? tmax : lifetimes[i] for i in eachindex(lifetimes))
    d = count(!, censored)
    d == 0 && return (tau = Inf, lo = at_risk / 3.0, hi = Inf, events = 0, at_risk = at_risk)
    chi2q(df, q) = df * (1 - 2 / (9df) + q * sqrt(2 / (9df)))^3   # Wilson-Hilferty
    lo = 2at_risk / chi2q(2d + 2, 1.959964)
    hi = 2at_risk / chi2q(2d, -1.959964)
    return (tau = at_risk / d, lo = lo, hi = hi, events = d, at_risk = at_risk)
end

# ---------------- parameter sets ----------------
# NOTE: aK is the ONLY difference between the two sets.
const MODELS = (monostable = (aK = 0.150, bK = 0.55, aCl = 0.10, bCl = 0.50),
                bistable   = (aK = 0.005, bK = 0.55, aCl = 0.10, bCl = 0.50))

# ================================================================ stages
function stage_fp()
    rows = Matrix{Float64}(undef, 0, 10)
    for (ti, tag) in enumerate(keys(MODELS))
        p = MODELS[tag]
        @printf("\n=== %s  (aK=%.3f, bCl=%.2f) ===\n", tag, p.aK, p.bCl)
        for (r, s) in fixed_points(p)
            y  = equilibrium_state(r, p)
            ev = sort(real.(eigvals(jacobian(y, p))); rev = true)
            @printf("   V* = %8.3f mV  dIss/dV = %+.4f  %-6s  Ca=%.4f gK=%.4f gCl=%.4f\n",
                    r, s, maximum(ev) < 0 ? "stable" : "SADDLE", y[2], y[3], y[4])
            println("      eigenvalues (1/ms): ",
                    join([@sprintf("%+.6f", e) for e in ev], ", "))
            rows = vcat(rows, [ti - 1 r s y[2] y[3] y[4] ev[1] ev[2] ev[3] ev[4]])
        end
    end
    savemat("fixed_points_jacobian.csv", rows)
end

stage_iv() = let Vg = collect(range(-95, 10; length = 2101))
    savemat("iv_curve.csv", hcat(Vg,
        [I_ss(v, MODELS.monostable) for v in Vg],
        [I_ss(v, MODELS.bistable)   for v in Vg]))
end

function stage_lattice()
    for tag in keys(MODELS)
        r = simulate(MODELS[tag]; record = true)
        for k in (:V_free, :V_driven, :V_final, :gK_final, :gCl_final, :Ca_final)
            savegrid("$(k)_$(tag).csv", getfield(r, k))
        end
        savemat("trace_$(tag).csv", reduce(vcat, [[a b c] for (a, b, c) in r.trace]))
        @printf("%-11s L=%7.2f  R=%7.2f  contrast=%6.2f mV   gK %.4f/%.4f   gCl %.4f/%.4f\n",
                tag, r.L, r.R, r.contrast,
                mean(r.gK_final[r.left]), mean(r.gK_final[r.right]),
                mean(r.gCl_final[r.left]), mean(r.gCl_final[r.right]))
        @printf("            min gK=%.4f  min gCl=%.4f  (guard %.3f, never active)\n",
                r.gmin[1], r.gmin[2], GFLOOR)
    end
end

function stage_threshold()
    rows = Matrix{Float64}(undef, 0, 2)
    for A in 4.0:1.0:26.0
        c = simulate(MODELS.bistable; amp = (A, IR), t3 = T3_SCAN).contrast
        @printf("   amp %5.1f -> contrast %6.2f mV\n", A, c)
        rows = vcat(rows, [A c])
    end
    savemat("threshold_scan.csv", rows)
end

function stage_phase()
    aKs  = collect(range(0.0, 0.12; length = 241))
    bCls = collect(range(0.30, 1.20; length = 181))
    grid = [n_fixed_points(a, b) for b in bCls, a in aKs]
    savemat("phase_grid.csv", grid)
    savemat("phase_axes_aK.csv", aKs)
    savemat("phase_axes_bCl.csv", bCls)
    crit = Matrix{Float64}(undef, 0, 2)
    for (i, b) in enumerate(bCls)
        idx = findall(>=(3), grid[i, :])
        crit = vcat(crit, [b (isempty(idx) ? NaN : aKs[maximum(idx)])])
    end
    savemat("phase_boundary.csv", crit)
    for b in (0.40, 0.50, 0.60, 0.70, 0.90, 1.10)
        j = argmin(abs.(bCls .- b))
        @printf("   bCl=%.2f  critical aK* = %.4f\n", b, crit[j, 2])
    end
end

function stage_coupling()
    rows = Matrix{Float64}(undef, 0, 3)
    for g in (0.010, 0.015, 0.020, 0.025, 0.030, 0.035, 0.045,
              0.060, 0.080, 0.100, 0.120, 0.140, 0.170, 0.200)
        cv = simulate(MODELS.bistable; ggj = g, vdep = true).contrast
        cc = simulate(MODELS.bistable; ggj = g, vdep = false).contrast
        @printf("   g_gj0=%6.3f   voltage-dependent %6.2f   constant %6.2f\n", g, cv, cc)
        rows = vcat(rows, [g cv cc])
    end
    savemat("coupling_sweep.csv", rows)
end

function stage_convergence()
    rows = Matrix{Float64}(undef, 0, 3)
    for h in (0.4, 0.2, 0.1, 0.05)
        c = simulate(MODELS.bistable; step = h).contrast
        @printf("   dt=%5.2f  contrast=%8.4f\n", h, c)
        rows = vcat(rows, [0.0 h c])
    end
    for m in (12, 16, 24, 32)
        c = simulate(MODELS.bistable; n = m).contrast
        @printf("   N =%4d   contrast=%8.4f\n", m, c)
        rows = vcat(rows, [1.0 Float64(m) c])
    end
    savemat("convergence.csv", rows)
end

function stage_replicates()
    rows = Matrix{Float64}(undef, 0, 5)
    for (ti, tag) in enumerate(keys(MODELS))
        cs = [simulate(MODELS[tag]; seed = s).contrast for s in 1:24]
        @printf("   %-11s n=24  mean=%8.4f  sd=%.2e  range=%.2e  retained=%d/24\n",
                tag, mean(cs), std(cs), maximum(cs) - minimum(cs), count(>(10), cs))
        rows = vcat(rows, [ti - 1 mean(cs) std(cs) minimum(cs) maximum(cs)])
    end
    savemat("replicates.csv", rows)
end


# ================================================================
# CELL-TO-CELL PARAMETER HETEROGENEITY
#
# The four regulated-conductance parameters (aK, bK, aCl, bCl) are drawn
# independently per cell from a lognormal with the model's value as mean and
# a single coefficient of variation s (the one manipulated factor):
#     x_i = x * exp(sigma z_i - sigma^2/2),   sigma^2 = ln(1 + s^2).
# The initial lattice is the reference one (seed 42) in every run, so only the
# parameter field differs between draws.  Each run is deterministic given
# the draw; the 24 draws per condition are a reproducibility statement
# (fraction of draws retaining), and cell-to-cell dispersion WITHIN one
# lattice is a property of that pattern, not run-to-run variability.
# The same fields are run with the model's gated junctions and, as the
# pinning control, with constant junctions of the same nominal strength.
# ================================================================
const HET_SPREADS = (0.0, 0.05, 0.10, 0.20, 0.30, 0.50)
const HET_NDRAW   = 24
const HET_COUPLINGS = ((1, ggj0), (0, ggj0), (0, 0.020))   # (vdep, ggj0)
const V_MID = 0.5 * (-75.255 + -27.187)     # midpoint between the two branches, mV

function draw_het(p, s, rng, nc)
    σ = sqrt(log1p(s^2))
    f() = exp.(σ .* randn(rng, nc) .- σ^2 / 2)
    return (aK = p.aK .* f(), bK = p.bK .* f(), aCl = p.aCl .* f(), bCl = p.bCl .* f())
end

function het_row(s, d, code, g, het, r)
    L, R = r.left, r.right
    fmono = mean(n_fixed_points(het.aK[i], het.bCl[i]; bK = het.bK[i], aCl = het.aCl[i]) < 3
                 for i in eachindex(het.aK))
    cv(x) = std(x) / mean(x)
    v = Float64[s, d, code, g, r.contrast, r.contrast_driven, r.contrast > 0.5 * 47.5627,
                mean(r.V_final[L] .> V_MID), mean(r.V_final[R] .> V_MID),
                std(r.V_final[L]), std(r.V_final[R]),
                mean(r.gK_final[L]), cv(r.gK_final[L]), mean(r.gK_final[R]), cv(r.gK_final[R]),
                mean(r.gCl_final[L]), cv(r.gCl_final[L]), mean(r.gCl_final[R]), cv(r.gCl_final[R]),
                cv(het.aK), cv(het.bK), cv(het.aCl), cv(het.bCl), fmono, r.gmin[1], r.gmin[2]]
    return permutedims(v)
end

# columns: 1 s  2 draw  3 vdep  4 ggj0  5 contrast  6 contrast_driven  7 retained
#          8 fracdep_L  9 fracdep_R  10 sdV_L  11 sdV_R
#          12 gK_L 13 cvgK_L 14 gK_R 15 cvgK_R  16 gCl_L 17 cvgCl_L 18 gCl_R 19 cvgCl_R
#          20-23 realised cv(aK,bK,aCl,bCl)  24 frac locally monostable  25 min gK  26 min gCl
function stage_heterogeneity()
    p = MODELS.bistable
    rows = Matrix{Float64}(undef, 0, 26)
    for s in HET_SPREADS
        hets = [draw_het(p, s, Random.Xoshiro(500_000 + round(Int, 1000s) + d), n_cells)
                for d in 1:HET_NDRAW]
        for (vd, g) in HET_COUPLINGS
            res = Vector{Any}(undef, HET_NDRAW)
            Threads.@threads for d in 1:HET_NDRAW
                res[d] = simulate(p; het = hets[d], ggj = g, vdep = vd == 1)
            end
            for d in 1:HET_NDRAW
                rows = vcat(rows, het_row(s, d, vd, g, hets[d], res[d]))
            end
            c = [r.contrast for r in res]
            @printf("   s=%.2f  %s g=%.3f  retain %2d/%d  contrast median %6.2f [%6.2f, %6.2f]  sdV L/R %.2f/%.2f  cv gK L/R %.3f/%.3f  mono %.3f\n",
                    s, vd == 1 ? "gated   " : "constant", g, count(c .> 0.5 * 47.5627), HET_NDRAW,
                    median(c), minimum(c), maximum(c),
                    mean(std(r.V_final[r.left]) for r in res), mean(std(r.V_final[r.right]) for r in res),
                    mean(std(r.gK_final[r.left]) / mean(r.gK_final[r.left]) for r in res),
                    mean(std(r.gK_final[r.right]) / mean(r.gK_final[r.right]) for r in res),
                    mean(mean(n_fixed_points(h.aK[i], h.bCl[i]; bK = h.bK[i], aCl = h.aCl[i]) < 3
                              for i in 1:n_cells) for h in hets))
            # representative maps: first draw, gated junctions
            if vd == 1 && s in (0.10, 0.20)
                tag = @sprintf("het%03d", round(Int, 100s))
                r = res[1]; h = hets[1]
                savegrid("V_final_$(tag).csv", r.V_final)
                savegrid("gK_final_$(tag).csv", r.gK_final)
                savegrid("gCl_final_$(tag).csv", r.gCl_final)
                for k in (:aK, :bK, :aCl, :bCl)
                    savegrid("$(k)_field_$(tag).csv", getfield(h, k))
                end
            end
        end
    end
    savemat("heterogeneity.csv", rows)
end

# ================================================================
# JUNCTIONAL GATING KINETICS
#
# The reference model closes the junction instantaneously with the
# transjunctional voltage.
# Here every bond carries its own conductance relaxing toward g_gj(dV) with
# time constant tau_gj (one manipulated factor; 0 = instantaneous baseline),
# starting fully open at g_gj0.  Two questions: does the domain still get
# WRITTEN when the bonds close slowly during the 600 ms stimulus, and does
# the retention window in g_gj0 survive a finite tau_gj.
# ================================================================
const TAUGJ_GRID = (0.0, 10.0, 50.0, 200.0, 500.0, 1000.0, 1500.0, 2000.0, 2500.0, 3000.0, 4000.0, 5000.0, 10000.0)    # ms
const GGJ_GRID   = (0.010, 0.015, 0.020, 0.025, 0.030, 0.035, 0.045,
                    0.060, 0.080, 0.100, 0.120, 0.140, 0.170, 0.200)

# columns: taugj  contrast(8 s)  contrast_driven  contrast(32 s)  wall-bond g  bulk-bond g
function stage_junction_kinetics()
    p = MODELS.bistable
    rows = Matrix{Float64}(undef, 0, 6)
    for τ in TAUGJ_GRID
        r  = simulate(p; taugj = τ)
        rl = simulate(p; taugj = τ, t3 = 4T3)
        gE = r.gE_final
        # bonds crossing the two domain walls: e=2 bonds of columns n/2 and n
        wall = [gE[2, (j - 1) * N + i] for j in (N ÷ 2, N) for i in 1:N]
        bulk = [gE[2, (j - 1) * N + i] for j in (1, N ÷ 2 + 1) for i in 1:N]
        @printf("   tau_gj=%6.0f ms  written %6.2f  retained(8 s) %6.2f  (32 s) %6.2f  bond g wall/bulk %.4f/%.4f\n",
                τ, r.contrast_driven, r.contrast, rl.contrast, mean(wall), mean(bulk))
        rows = vcat(rows, [τ r.contrast r.contrast_driven rl.contrast mean(wall) mean(bulk)])
    end
    savemat("junction_kinetics.csv", rows)
    for τ in (0.0, 1000.0, 2000.0, 5000.0)
        r = simulate(p; taugj = τ, record = true)
        tag = @sprintf("tau%05d", round(Int, τ))
        savemat("junction_trace_$(tag).csv",
                hcat(reduce(vcat, [[a b c] for (a, b, c) in r.trace]), [b for (_, b) in r.btrace]))
    end
    # constant coupling for reference: how fast an ungated lattice homogenizes
    r = simulate(p; vdep = false, record = true)
    savemat("junction_trace_constant.csv",
            hcat(reduce(vcat, [[a b c] for (a, b, c) in r.trace]), [b for (_, b) in r.btrace]))

    # retention window in g_gj0 at finite tau_gj (gated junctions; a constant
    # junction has a constant target and is unaffected by tau_gj)
    rows = Matrix{Float64}(undef, 0, 4)
    for g in GGJ_GRID
        c0 = simulate(p; ggj = g).contrast
        c1 = simulate(p; ggj = g, taugj = 1000.0).contrast
        c5 = simulate(p; ggj = g, taugj = 5000.0).contrast
        @printf("   g_gj0=%6.3f   tau_gj=0 %6.2f   1 s %6.2f   5 s %6.2f\n", g, c0, c1, c5)
        rows = vcat(rows, [g c0 c1 c5])
    end
    savemat("junction_kinetics_window.csv", rows)

    # step-size check at the slowest gate
    rows = Matrix{Float64}(undef, 0, 3)
    for h in (0.4, 0.2, 0.1, 0.05)
        r = simulate(p; taugj = 5000.0, step = h)
        @printf("   dt=%.2f  tau_gj=5 s  written %.4f  retained %.4f\n", h, r.contrast_driven, r.contrast)
        rows = vcat(rows, [h r.contrast_driven r.contrast])
    end
    savemat("junction_kinetics_dt.csv", rows)
end

const NREP_STO = 24                     # replicates per condition (as in `replicates`)
const TMAX_STO = 200_000.0              # 200 s = 1000 tau_g memory window

function written_state(p; n = N, ggj = ggj0, vdep = true)
    r = simulate(p; n = n, ggj = ggj, vdep = vdep)
    return (V = r.V_final, gK = r.gK_final, gCl = r.gCl_final, Ca = r.Ca_final,
            contrast = r.contrast)
end

# summary row: nch gamma events at_risk tau_mle lo hi survfrac median mean sd min max clamp
function summarise(nch, g, lt, cs, tmax, clamp)
    m  = lifetime_mle(lt, cs, tmax)
    lc = [cs[i] ? tmax : lt[i] for i in eachindex(lt)]      # censored -> tmax
    ev = .!cs
    # median over ALL replicates with censored entries at tmax: every censored
    # lifetime exceeds every observed one, so when more than half died the
    # 12th/13th order statistics are observed deaths and this equals the
    # Kaplan-Meier median (median(lt[ev]) alone would be biased low).
    med = count(ev) > NREP_STO ÷ 2 ? median(lc) : NaN
    mu  = all(ev) ? mean(lt) : NaN
    sd  = all(ev) ? std(lt)  : NaN
    return [nch g m.events m.at_risk m.tau m.lo m.hi (1 - m.events / length(lt)) med mu sd minimum(lc) maximum(lc) clamp]
end

function sweep_lattice(p, init, n, nchs; tmax = TMAX_STO, ggj = ggj0, vdep = true,
                       step = DT_STO, label = "")
    thresh = 0.5 * init.contrast
    rows = Matrix{Float64}(undef, 0, 6)      # nch gamma rep lifetime censored clamp
    summ = Matrix{Float64}(undef, 0, 14)
    for nch in nchs
        g = nch_to_gamma(nch)
        res = Vector{Any}(undef, NREP_STO)
        Threads.@threads for r in 1:NREP_STO
            rng = Random.Xoshiro(1000 * round(Int, nch) + r)
            res[r] = run_noisy(p, init; n = n, gamma = g, rng = rng, tmax = tmax,
                               thresh = thresh, ggj = ggj, vdep = vdep, step = step)
        end
        lt = [x.lifetime for x in res]; cs = [x.censored for x in res]
        cf = mean(x.clamp_fraction for x in res)
        row = summarise(nch, g, lt, cs, tmax, cf)
        @printf("   %-12s N_ch=%5.0f  events=%2d/%d  median=%9.0f ms  range=[%.0f, %.0f]  clamp=%.3f\n",
                label, nch, row[3], NREP_STO, row[9], row[12], row[13], cf)
        for r in 1:NREP_STO
            rows = vcat(rows, [nch g r (cs[r] ? tmax : lt[r]) Float64(cs[r]) res[r].clamp_fraction])
        end
        summ = vcat(summ, row)
    end
    return rows, summ
end

const NCH_GRID = (4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 16.0, 17.0, 18.0, 20.0, 25.0, 30.0)

function stage_stochastic()
    p = MODELS.bistable
    init = written_state(p)
    @printf("   deterministic written state: contrast %.4f mV (threshold %.2f)\n",
            init.contrast, 0.5init.contrast)

    # (1) primary: lattice lifetime vs channel number at the operating point
    rows, summ = sweep_lattice(p, init, N, NCH_GRID; label = "lattice")
    savemat("stochastic_lattice_reps.csv", rows)
    savemat("stochastic_lattice_summary.csv", summ)

    # (2) reference: single isolated cell, same noise model, longer window
    tmax1 = 600_000.0
    rows = Matrix{Float64}(undef, 0, 5); summ = Matrix{Float64}(undef, 0, 14)
    for nch in NCH_GRID
        g = nch_to_gamma(nch)
        res = Vector{Any}(undef, NREP_STO)
        Threads.@threads for r in 1:NREP_STO
            res[r] = single_cell_escape(p; gamma = g, tmax = tmax1,
                        rng = Random.Xoshiro(7_000_000 + 1000 * round(Int, nch) + r))
        end
        lt = [x.lifetime for x in res]; cs = [x.censored for x in res]
        row = summarise(nch, g, lt, cs, tmax1, NaN)
        @printf("   single       N_ch=%5.0f  events=%2d/%d  tau_MLE=%10.0f ms  [%.0f, %.0f]\n",
                nch, row[3], NREP_STO, row[5], row[6], row[7])
        for r in 1:NREP_STO
            rows = vcat(rows, [nch g r (cs[r] ? tmax1 : lt[r]) Float64(cs[r])])
        end
        summ = vcat(summ, row)
    end
    savemat("stochastic_single_reps.csv", rows)
    savemat("stochastic_single_summary.csv", summ)

    # (3) example contrast traces and the column profile (wall erosion)
    for nch in (6.0, 10.0, 15.0, 25.0)
        r = run_noisy(p, init; n = N, gamma = nch_to_gamma(nch),
                      rng = Random.Xoshiro(99), tmax = TMAX_STO, thresh = -Inf,
                      record_every = 20.0, record_profile = true)
        savemat(@sprintf("stochastic_trace_Nch%03d.csv", round(Int, nch)),
                reduce(vcat, [[a b] for (a, b) in r.trace]))
        savemat(@sprintf("stochastic_profile_Nch%03d.csv", round(Int, nch)),
                reduce(hcat, r.profile)')
    end
end

# secondary sweeps at one channel number where lattice lifetimes are measurable
const NCH_SEC = 12.0

function stage_stochastic_secondary()
    p = MODELS.bistable
    # (a) coupling strength: gated junctions, plus constant junctions where a
    #     deterministic domain exists at all
    rows = Matrix{Float64}(undef, 0, 16)     # ggj vdep summary(14)
    for (g, vd) in ((0.0, 1), (0.010, 1), (0.020, 1), (0.035, 1), (0.060, 1), (0.090, 1),
                    (0.010, 0), (0.015, 0))
        init = written_state(p; ggj = g, vdep = vd == 1)
        if init.contrast < 10
            println("   g_gj0=$g vdep=$vd: no deterministic domain (contrast $(round(init.contrast; digits=2))), skipped")
            continue
        end
        _, s = sweep_lattice(p, init, N, (NCH_SEC,); ggj = g, vdep = vd == 1,
                             label = @sprintf("ggj=%.3f v%d", g, vd))
        rows = vcat(rows, [g Float64(vd) s])
    end
    savemat("stochastic_coupling.csv", rows)
    # (a') does the depinning threshold move with coupling?  N_ch scan at
    #      weak and strong gated coupling (operating point is in NCH_GRID)
    rows = Matrix{Float64}(undef, 0, 15)
    for (g, grid) in ((0.010, (12.0, 15.0, 17.0, 20.0, 25.0)),
                      (0.090, (12.0, 15.0, 17.0, 20.0, 25.0, 35.0, 50.0, 70.0)))
        init = written_state(p; ggj = g)
        _, s = sweep_lattice(p, init, N, grid; ggj = g, label = @sprintf("ggj=%.3f", g))
        rows = vcat(rows, [fill(g, size(s, 1)) s])
    end
    savemat("stochastic_coupling_threshold.csv", rows)
    # (b) basin depth: a_K alone, moving toward the boundary at a_K* = 0.0155
    rows = Matrix{Float64}(undef, 0, 15)
    for aK in (0.0025, 0.005, 0.0075, 0.010, 0.0125)
        q = (aK = aK, bK = p.bK, aCl = p.aCl, bCl = p.bCl)
        init = written_state(q)
        if init.contrast < 10
            println("   aK=$aK: no deterministic domain, skipped"); continue
        end
        _, s = sweep_lattice(q, init, N, (NCH_SEC,); label = @sprintf("aK=%.4f", aK))
        rows = vcat(rows, [aK s])
    end
    savemat("stochastic_aK.csv", rows)
    # (c) lattice size (domain width = N/2 columns)
    rows = Matrix{Float64}(undef, 0, 15)
    for m in (8, 12, 16, 24)
        init = written_state(p; n = m)
        _, s = sweep_lattice(p, init, m, (NCH_SEC,); label = "N=$m")
        rows = vcat(rows, [Float64(m) s])
    end
    savemat("stochastic_size.csv", rows)
end

function stage_stochastic_convergence()
    p = MODELS.bistable
    init = written_state(p)
    rows = Matrix{Float64}(undef, 0, 15)
    for h in (0.2, 0.1, 0.05, 0.025)
        _, s = sweep_lattice(p, init, N, (NCH_SEC,); step = h,
                             label = @sprintf("dt=%.2f", h))
        rows = vcat(rows, [h s])
    end
    savemat("stochastic_dt_check.csv", rows)
end

const STAGES = Dict("fp" => stage_fp, "iv" => stage_iv, "lattice" => stage_lattice,
                    "threshold" => stage_threshold, "phase" => stage_phase,
                    "coupling" => stage_coupling, "convergence" => stage_convergence,
                    "replicates" => stage_replicates,
                    "heterogeneity" => stage_heterogeneity,
                    "junction_kinetics" => stage_junction_kinetics,
                    "stochastic" => stage_stochastic,
                    "stochastic_secondary" => stage_stochastic_secondary,
                    "stochastic_convergence" => stage_stochastic_convergence)
const ORDER = ["fp", "iv", "lattice", "threshold", "phase",
               "coupling", "convergence", "replicates",
               "heterogeneity", "junction_kinetics",
               "stochastic", "stochastic_secondary", "stochastic_convergence"]

if abspath(PROGRAM_FILE) == @__FILE__
    for name in (isempty(ARGS) ? ORDER : ARGS)
        println("\n---------- $name ----------")
        STAGES[name]()
    end
    println("\nresults in $OUT/")
end
