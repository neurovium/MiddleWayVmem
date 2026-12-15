"""
make_figures.py -- builds paper Figs. 1-7 from the simulation CSVs.

Reads ../results/*.csv (the reference output of the Julia implementation) and
writes each figure as .pdf (vector), .svg (vector, editable text) and .png
(raster preview) into ../figures/. No simulation is run here.

Environment overrides:
    MIDDLEWAY_RESULTS   directory to read CSVs from  (e.g. results_python)
    MIDDLEWAY_FIGURES   directory to write figures to

Usage (from the repository root):
    python python/make_figures.py                    # all figures
    python python/make_figures.py stochastic         # one figure

Figure names: loop bifurcation lattice coupling heterogeneity
              junction_kinetics stochastic
(Fig. 8 of the paper is a TikZ schematic and is not generated from data.)
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.colors import LinearSegmentedColormap, ListedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.environ.get("MIDDLEWAY_RESULTS", os.path.join(HERE, "..", "results"))
FIG = os.environ.get("MIDDLEWAY_FIGURES", os.path.join(HERE, "..", "figures"))
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif"],
    "mathtext.fontset": "dejavuserif",
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})

COL, WIDE = 3.375, 6.9          # REVTeX single- and double-column widths (in)
INK, ACC, WARM = "#1a1a1a", "#1f5c8b", "#b5482a"
VCMAP = LinearSegmentedColormap.from_list(
    "vmem", ["#12324d", "#3b7ea1", "#a9c9d6", "#e8e2d5", "#e3a86b", "#c0603a", "#7d2d18"])

# Line styles as well as colour, so the figures survive greyscale printing.
STY_MONO = dict(color=ACC, lw=1.3, ls=(0, (4.5, 1.8)))
STY_BI = dict(color=WARM, lw=1.3, ls="-")

AK_MONO, AK_BI, BCL = 0.150, 0.005, 0.50


def save(fig, stem):
    for ext in ("pdf", "svg", "png"):
        fig.savefig(os.path.join(FIG, f"{stem}.{ext}"),
                    dpi=400 if ext == "png" else None,
                    transparent=(ext == "svg"))
    plt.close(fig)
    print("wrote", stem, "(pdf/svg/png)")


def load(name):
    return np.loadtxt(os.path.join(RES, name), delimiter=",")


# =====================================================================
# Figure 1 -- the middle-way loop
# =====================================================================
def figure_loop():
    fig, ax = plt.subplots(figsize=(COL, 2.65))
    ax.set_xlim(0, 10); ax.set_ylim(0.0, 7.9); ax.axis("off")

    tiers = [
        (6.55, "Tissue anatomy", "macroscopic outcome", "#f2ece2"),
        (4.00, r"Bioelectric pattern  $\{V_i\}$", "mesoscopic memory field", "#dce7ee"),
        (1.45, "Ion-channel ensembles", "microscopic readout and actuation", "#f2ece2"),
    ]
    for y, title, sub, fc in tiers:
        ax.add_patch(FancyBboxPatch((0.35, y - 0.60), 9.3, 1.20,
                                    boxstyle="round,pad=0.06,rounding_size=0.12",
                                    fc=fc, ec=INK, lw=0.7))
        ax.text(5.0, y + 0.20, title, ha="center", va="center", fontsize=9.0)
        ax.text(5.0, y - 0.28, sub, ha="center", va="center",
                fontsize=7.4, color="#4a4a4a", style="italic")

    def arrow(x, y0, y1, color):
        ax.add_patch(FancyArrowPatch((x, y0), (x, y1),
                                     arrowstyle="-|>", mutation_scale=9,
                                     lw=1.1, color=color, shrinkA=0, shrinkB=0))

    arrow(2.6, 2.13, 3.28, ACC)
    arrow(7.4, 3.28, 2.13, WARM)
    ax.text(2.35, 2.70, "collective\ncoupling", ha="right", va="center",
            fontsize=7.6, color=ACC, linespacing=1.15)
    ax.text(7.65, 2.70, "conductance\nconstraint", ha="left", va="center",
            fontsize=7.6, color=WARM, linespacing=1.15)

    arrow(2.6, 4.68, 5.83, ACC)
    arrow(7.4, 5.83, 4.68, WARM)
    ax.text(2.35, 5.25, "instructive\npre-pattern", ha="right", va="center",
            fontsize=7.6, color=ACC, linespacing=1.15)
    ax.text(7.65, 5.25, "boundary\nconditions", ha="left", va="center",
            fontsize=7.6, color=WARM, linespacing=1.15)

    ax.text(5.0, 0.34, "internal operation selection:", ha="center", va="center",
            fontsize=8.0, color=INK)
    ax.text(5.0, -0.18, r"$m_{n+1}=F_{C(R(m_n))}(m_n)$", ha="center", va="center",
            fontsize=9.6, color=INK)
    save(fig, "fig1_loop")


# =====================================================================
# Figure 2 -- I-V curve, phase boundary, writing threshold
# =====================================================================
def figure_bifurcation():
    iv = load("iv_curve.csv")
    V, I_mono, I_bi = iv[:, 0], iv[:, 1], iv[:, 2]
    scan = load("threshold_scan.csv")
    fpj = load("fixed_points_jacobian.csv")
    grid = load("phase_grid.csv")
    aKs = load("phase_axes_aK.csv")
    bCls = load("phase_axes_bCl.csv")

    mono_fp = fpj[fpj[:, 0] == 0][:, 1]
    bi_fp = fpj[fpj[:, 0] == 1]
    bi_stable = bi_fp[bi_fp[:, 6] < 0][:, 1]
    bi_saddle = bi_fp[bi_fp[:, 6] > 0][:, 1]

    fig, (ax, px, bx) = plt.subplots(1, 3, figsize=(WIDE, 2.45),
                                     gridspec_kw={"width_ratios": [1.55, 1.05, 1.0]})

    # ---- (a) steady-state I-V -------------------------------------------
    ax.axhline(0, color="#999", lw=0.5, zorder=1)
    ax.plot(V, I_mono, label=rf"$a_K={AK_MONO:.3f}$  (monostable)", **STY_MONO)
    ax.plot(V, I_bi, label=rf"$a_K={AK_BI:.3f}$  (bistable)", **STY_BI)

    for v in mono_fp:
        ax.plot([v], [0], "o", ms=4.5, mfc=ACC, mec="w", mew=0.7, zorder=5)
    for v in bi_stable:
        ax.plot([v], [0], "o", ms=4.5, mfc=WARM, mec=WARM, mew=1.0, zorder=5)
    for v in bi_saddle:
        ax.plot([v], [0], "o", ms=4.5, mfc="white", mec=WARM, mew=1.0, zorder=5)

    # Labels are kept clear of the curves: the two red annotations sit in the
    # empty band below the zero line, the blue one above the monostable minimum.
    ax.annotate("saddle", xy=(bi_saddle[0], 0), xytext=(-52, -7.0),
                fontsize=6.6, color=WARM, ha="center", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.5, color=WARM,
                                shrinkA=2.5, shrinkB=2.5))
    ax.annotate("depolarized\nbranch", xy=(bi_stable[-1], 0), xytext=(-15, -9.6),
                fontsize=6.6, color=WARM, ha="center", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.5, color=WARM,
                                shrinkA=2.5, shrinkB=2.5))
    ax.annotate("no zero crossing", xy=(-33.0, 8.6),
                xytext=(-55, 19.2), fontsize=6.6, color=ACC, ha="left",
                arrowprops=dict(arrowstyle="->", lw=0.5, color=ACC,
                                shrinkA=2.5, shrinkB=1.5))

    ax.set_xlabel(r"$V_\mathrm{mem}$  (mV)")
    ax.set_ylabel(r"$I_\mathrm{ss}$  ($\mu$A cm$^{-2}$)")
    ax.set_xlim(-95, 5); ax.set_ylim(-13, 31)
    ax.legend(frameon=False, loc="upper left", handlelength=1.9, fontsize=6.8)
    ax.set_title("(a)  steady-state current", loc="left")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    # ---- (b) phase diagram in (a_K, b_Cl) --------------------------------
    px.set_facecolor("#eef2f5")
    pb = load("phase_boundary.csv")
    ok = ~np.isnan(pb[:, 1])
    px.fill_betweenx(pb[ok, 0], 0.0, pb[ok, 1], color="#f0d9cf", lw=0)
    px.plot(pb[ok, 1], pb[ok, 0], color=WARM, lw=1.2)
    px.plot([AK_MONO], [BCL], "o", ms=5, mfc=ACC, mec="w", mew=0.8, zorder=6)
    px.plot([AK_BI], [BCL], "o", ms=5, mfc=WARM, mec="w", mew=0.8, zorder=6)
    px.annotate("", xy=(AK_BI + 0.005, BCL), xytext=(AK_MONO - 0.006, BCL),
                arrowprops=dict(arrowstyle="-|>", lw=0.9, color=INK,
                                shrinkA=0, shrinkB=0))
    px.text(0.082, 0.545, "one-factor change", fontsize=6.3, color=INK, ha="center")
    px.text(0.112, 0.78, "monostable", fontsize=6.6, color="#3f5566", ha="center")
    px.text(0.026, 1.09, "bistable", fontsize=6.6, color="#8a4630", ha="center")
    px.set_xlabel(r"$a_K$  (mS cm$^{-2}$)")
    px.set_ylabel(r"$b_{\mathrm{Cl}}$  (mS cm$^{-2}$)")
    px.set_xlim(0, 0.165); px.set_ylim(0.30, 1.20)
    px.set_title("(b)  saddle-node boundary", loc="left")

    # ---- (c) writing threshold -------------------------------------------
    bx.plot(scan[:, 0], scan[:, 1], "o-", color=WARM, lw=1.1, ms=3.2,
            mfc="white", mew=0.9)
    bx.axhline(0, color="#999", lw=0.5)
    bx.set_xlabel(r"$I^\mathrm{ext}_L$  ($\mu$A cm$^{-2}$)")
    bx.set_ylabel("retained contrast  (mV)")
    bx.set_title("(c)  all-or-none writing", loc="left")
    bx.set_ylim(-3, 54)
    for s in ("top", "right"):
        bx.spines[s].set_visible(False)

    fig.tight_layout(w_pad=1.6)
    save(fig, "fig2_bifurcation")


# =====================================================================
# Figure 3 -- lattice: monostable vs bistable
# =====================================================================
def figure_lattice():
    fig = plt.figure(figsize=(WIDE, 3.45))
    # Column 3 is an empty spacer: it keeps the trace-panel tick labels and
    # y-axis label from bleeding into the "8000 ms after removal" heatmaps.
    gs = fig.add_gridspec(2, 5, width_ratios=[1, 1, 1, 0.26, 1.55],
                          hspace=0.30, wspace=0.32,
                          left=0.055, right=0.985, top=0.86, bottom=0.12)

    vmin, vmax = -85, -20
    panels = ["V_free", "V_driven", "V_final"]
    heads = ["free run", "stimulus on", "8000 ms after removal"]
    rows = [("monostable", "monostable local dynamics"),
            ("bistable", "bistable local dynamics")]

    for r, (tag, rowlab) in enumerate(rows):
        for c, key in enumerate(panels):
            ax = fig.add_subplot(gs[r, c])
            im = ax.imshow(load(f"{key}_{tag}.csv"), cmap=VCMAP,
                           vmin=vmin, vmax=vmax, interpolation="nearest")
            ax.set_xticks([]); ax.set_yticks([])
            for s in ax.spines.values():
                s.set_linewidth(0.6)
            if r == 0:
                ax.set_title(heads[c], fontsize=7.4, pad=4)
            if c == 0:
                ax.set_ylabel(rowlab, fontsize=7.4)
            if c == 1:
                ax.axvline(5.5, color="w", lw=0.8, ls=(0, (2, 1.6)))

        tx = fig.add_subplot(gs[r, 4])
        tr = load(f"trace_{tag}.csv")
        tx.axvspan(800, 1400, color="#e9e3d8", lw=0)
        tx.plot(tr[:, 0], tr[:, 1], color=WARM, lw=1.0, label="left half")
        tx.plot(tr[:, 0], tr[:, 2], color=ACC, lw=1.0, ls=(0, (4.5, 1.8)),
                label="right half")
        tx.set_xlim(0, tr[-1, 0]); tx.set_ylim(-88, -5)
        tx.set_ylabel(r"$\langle V\rangle$ (mV)")
        for s in ("top", "right"):
            tx.spines[s].set_visible(False)
        if r == 0:
            tx.text(1100, -12, "stim", ha="center", fontsize=6.4, color="#6a6055")
            tx.legend(frameon=False, loc="upper right", handlelength=1.8)
        else:
            tx.set_xlabel("time (ms)")

    cax = fig.add_axes([0.175, 0.035, 0.20, 0.020])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_label(r"$V_\mathrm{mem}$ (mV)", fontsize=7)
    cb.ax.tick_params(labelsize=6.4, width=0.5)
    cb.outline.set_linewidth(0.5)
    save(fig, "fig3_lattice")


# =====================================================================
# Figure 4 -- coupling regime: local bistability is not sufficient
# =====================================================================
def figure_coupling():
    cs = load("coupling_sweep.csv")
    g, c_vdep, c_const = cs[:, 0], cs[:, 1], cs[:, 2]

    fig, ax = plt.subplots(figsize=(COL, 2.35))
    ax.plot(g, c_vdep, "o-", color=WARM, lw=1.2, ms=3.2, mfc="white", mew=0.9,
            label="voltage-dependent $g_{gj}$")
    ax.plot(g, c_const, "s--", color=ACC, lw=1.2, ms=3.0, mfc="white", mew=0.9,
            label="constant $g_{gj}$")
    ax.axvline(0.035, color="#999", lw=0.6, ls=(0, (1.5, 1.5)))
    ax.text(0.0385, 13, "model\noperating\npoint", fontsize=6.3, color="#666",
            linespacing=1.2)
    # Endpoints are the two curves' own crossings of y = 30 mV (constant g_gj
    # at g_gj0 = 0.0174, voltage-dependent g_gj at 0.1100), so the arrow is
    # bounded by the curves instead of running across the red one. The label is
    # centred on the arrow in log-x and likewise stays inside both crossings.
    ax.annotate("", xy=(0.1090, 30), xytext=(0.0178, 30),
                arrowprops=dict(arrowstyle="<->", lw=0.7, color="#8a8378"))
    ax.text(0.0440, 32.5, r"$\approx 7\times$ wider retention window", fontsize=6.3,
            color="#6a6055", ha="center")
    ax.set_xscale("log")
    ax.set_xlabel(r"gap-junction coupling  $g_{gj0}$  (mS cm$^{-2}$)")
    ax.set_ylabel("retained contrast  (mV)")
    ax.set_ylim(-3, 66)
    ax.legend(frameon=False, loc="upper left", handlelength=2.2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    save(fig, "fig4_coupling")


# =====================================================================
# Figure 7 -- gating noise and the lifetime of the written domain
# =====================================================================
# summary CSV columns (Julia `summarise`):
#  0 nch 1 gamma 2 events 3 at_risk 4 tau_mle 5 lo 6 hi 7 survfrac
#  8 median 9 mean 10 sd 11 min 12 max 13 clamp
TMAX_LATTICE, TMAX_SINGLE, NREP = 200.0, 600.0, 24        # s
GREY = "#6a6055"


def _lattice_points(ax, S, color, marker, label, tmax=TMAX_LATTICE, ls="-", lw=1.1,
                    zorder=3):
    """Median with min-max bars where every replicate died; censored
    conditions (not all replicates died) are drawn as open markers at the
    window with an upward arrow."""
    nch, ev, med, lo, hi = S[:, 0], S[:, 2], S[:, 8] / 1e3, S[:, 11] / 1e3, S[:, 12] / 1e3
    full = ev == NREP
    ax.plot(nch[full], med[full], marker=marker, color=color, ls=ls, lw=lw, ms=3.4,
            mfc="white", mew=0.9, label=label, zorder=zorder)
    ax.errorbar(nch[full], med[full], yerr=[med[full] - lo[full], hi[full] - med[full]],
                fmt="none", ecolor=color, elinewidth=0.7, capsize=1.5, zorder=zorder)
    cen = ~full
    if cen.any():
        # partially censored: median of observed deaths is still defined if >half died
        part = cen & (ev > NREP // 2)
        ax.plot(nch[part], med[part], marker=marker, color=color, ls="none", ms=3.4,
                mfc="white", mew=0.9, zorder=zorder)
        ax.errorbar(nch[part], med[part], yerr=[med[part] - lo[part], np.full(part.sum(), 0.0)],
                    fmt="none", ecolor=color, elinewidth=0.7, capsize=1.5, zorder=zorder)
        ax.plot(nch[part], np.full(part.sum(), tmax), marker="^", color=color, ls="none",
                ms=3.0, mfc="white", mew=0.8, zorder=zorder)
        none = cen & ~part
        ax.plot(nch[none], np.full(none.sum(), tmax), marker="^", color=color, ls="none",
                ms=3.0, mfc="white", mew=0.8, zorder=zorder)


def _band_label(ax, x, y=2.2e4):
    """Name the shaded band above the lattice observation window (right-aligned,
    upper right, where neither legend nor data sit)."""
    ax.text(x, y, "beyond 200 s\nlattice window", fontsize=6.3, color=GREY,
            ha="right", va="center", linespacing=1.15, style="italic")


def figure_stochastic():
    L = load("stochastic_lattice_summary.csv")
    Sg = load("stochastic_single_summary.csv")
    CT = load("stochastic_coupling_threshold.csv")      # ggj + 14
    CP = load("stochastic_coupling.csv")                # ggj vdep + 14
    AK = load("stochastic_aK.csv")                      # aK + 14

    fig = plt.figure(figsize=(WIDE, 4.55))
    gs = fig.add_gridspec(2, 3, wspace=0.42, hspace=0.50,
                          left=0.065, right=0.985, top=0.965, bottom=0.095)
    axs = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(3)]
    for ax in axs:
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    for ax, letter in zip(axs, "abcdef"):
        ax.text(-0.22, 1.04, f"({letter})", transform=ax.transAxes, fontsize=8.5,
                fontweight="bold", va="bottom")

    # ---- (a) contrast traces ----------------------------------------------
    ax = axs[0]
    shades = {6: "#e39b7f", 10: WARM, 15: "#7d2d18", 25: INK}
    styles = {6: "-", 10: "-", 15: "-", 25: (0, (4.5, 1.8))}
    for nch in (6, 10, 15, 25):
        tr = load(f"stochastic_trace_Nch{nch:03d}.csv")
        ax.plot(tr[:, 0] / 1e3, tr[:, 1], color=shades[nch], lw=0.9, ls=styles[nch],
                label=rf"$N_\mathrm{{ch}}={nch}$")
    ax.axhline(0.5 * 47.5627, color=GREY, lw=0.6, ls=(0, (1.5, 1.5)))
    # label sits at the right edge, above the dotted line, where no trace passes
    # (traces there are either at ~47 mV or at ~0 mV)
    ax.text(29.6, 0.5 * 47.5627 + 1.5, "half contrast", fontsize=6.3, color=GREY,
            ha="right", va="bottom")
    ax.set_xlim(0, 30); ax.set_ylim(-4, 54)
    ax.set_xlabel("time after writing (s)")
    ax.set_ylabel("contrast  (mV)")
    ax.legend(frameon=False, loc="lower right", handlelength=1.8, fontsize=6.5,
              bbox_to_anchor=(1.03, 0.08), labelspacing=0.35)

    # ---- (b) space-time profile: fraction of depolarised cells per column ----
    ax = axs[1]
    P = load("stochastic_profile_Nch015.csv")
    t = P[:, 0] / 1e3; F = P[:, 1:].T / 12.0          # columns x time
    keep = t <= 20.0
    im = ax.imshow(F[:, keep], aspect="auto", origin="lower", cmap=VCMAP, vmin=0, vmax=1,
                   extent=[0, t[keep][-1], 0.5, 12.5], interpolation="nearest")
    ax.axhline(6.5, color="w", lw=0.8, ls=(0, (2, 1.6)))
    ax.set_xlabel("time after writing (s)")
    ax.set_ylabel("lattice column")
    ax.set_yticks([1, 3, 6, 9, 12])
    ax.text(0.97, 0.90, r"$N_\mathrm{ch}=15$", transform=ax.transAxes, ha="right",
            fontsize=6.8, color="w")
    ax.text(0.5, 0.66, "hyperpolarized domain", transform=ax.transAxes, ha="center",
            fontsize=6.3, color="w")
    ax.text(0.20, 0.30, "depolarized\ndomain", transform=ax.transAxes, ha="center",
            fontsize=6.3, color="w", linespacing=1.15)
    cax = fig.add_axes([ax.get_position().x0 + 0.005, ax.get_position().y1 + 0.012,
                        ax.get_position().width * 0.55, 0.014])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[0, 0.5, 1])
    cb.ax.tick_params(labelsize=6.0, width=0.5, pad=1.5)
    cb.ax.xaxis.set_ticks_position("top"); cb.ax.xaxis.set_label_position("top")
    cb.set_label("fraction depolarized", fontsize=6.3, labelpad=1.5)
    cb.outline.set_linewidth(0.5)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(True)

    # ---- (c) lifetime vs N_ch: coupled domain vs isolated cell ---------------
    ax = axs[2]
    _lattice_points(ax, L, WARM, "o", "coupled domain")
    # single cell: exponential MLE with 95% CI; censored -> arrow at window
    nch, ev, tau, lo, hi = Sg[:, 0], Sg[:, 2], Sg[:, 4] / 1e3, Sg[:, 5] / 1e3, Sg[:, 6] / 1e3
    obs = ev > 0
    ax.plot(nch[obs], tau[obs], "s", color=ACC, ms=3.0, mfc="white", mew=0.9,
            ls=(0, (4.5, 1.8)), lw=1.0, label="isolated cell")
    ax.errorbar(nch[obs], tau[obs], yerr=[tau[obs] - lo[obs], np.maximum(np.minimum(hi[obs], 1e5) - tau[obs], 0.0)],
                fmt="none", ecolor=ACC, elinewidth=0.7, capsize=1.5)
    ax.plot(nch[~obs], np.full((~obs).sum(), TMAX_SINGLE), "^", color=ACC, ms=3.0,
            mfc="white", mew=0.8)
    ax.axhspan(TMAX_LATTICE, 3e5, color="#f1ede6", lw=0, zorder=0)
    ax.plot([], [], "^", color=GREY, ms=3.0, mfc="white", mew=0.8, ls="none",
            label="no loss in window")
    _band_label(ax, 31.6, y=1.7e3)          # between legend and censored triangles
    ax.set_yscale("log"); ax.set_ylim(0.4, 3e5); ax.set_xlim(2, 32)
    ax.set_xlabel(r"open channels per cell  $N_\mathrm{ch}$")
    ax.set_ylabel("domain lifetime  (s)")
    hnd, lab = ax.get_legend_handles_labels()
    tri = [i for i, l in enumerate(lab) if l.startswith("no loss")]
    main = [i for i in range(len(lab)) if i not in tri]
    leg1 = ax.legend([hnd[i] for i in main], [lab[i] for i in main], frameon=False, loc="upper left",
                     handlelength=1.8, fontsize=6.5, labelspacing=0.35, bbox_to_anchor=(-0.02, 1.02))
    ax.add_artist(leg1)                     # triangle entry goes to the empty lower-right corner
    ax.legend([hnd[i] for i in tri], ["no loss in window"], frameon=False, loc="lower right",
              handlelength=1.8, fontsize=6.5, bbox_to_anchor=(1.02, -0.01))

    # ---- (d) threshold shifts with coupling ---------------------------------
    ax = axs[3]
    cols = {0.010: "#e39b7f", 0.035: WARM, 0.090: "#7d2d18"}
    marks = {0.010: "v", 0.035: "o", 0.090: "D"}
    for g in (0.010, 0.035, 0.090):
        S = L if g == 0.035 else CT[np.isclose(CT[:, 0], g), 1:]
        _lattice_points(ax, S, cols[g], marks[g], rf"$g_{{gj0}}={g:.3f}$")
    ax.axhspan(TMAX_LATTICE, 3e5, color="#f1ede6", lw=0, zorder=0)
    _band_label(ax, 74.0)
    ax.set_yscale("log"); ax.set_ylim(0.4, 3e5); ax.set_xlim(2, 75)
    ax.set_xlabel(r"open channels per cell  $N_\mathrm{ch}$")
    ax.set_ylabel("domain lifetime  (s)")
    ax.legend(frameon=False, loc="upper left", handlelength=2.0, fontsize=6.5)

    # ---- (e) coupling at fixed N_ch: gated vs constant vs uncoupled ---------
    ax = axs[4]
    gated = CP[CP[:, 1] == 1]; const = CP[CP[:, 1] == 0]
    g0 = gated[np.isclose(gated[:, 0], 0.0)]
    gpos = gated[gated[:, 0] > 0]
    ax.axhline(g0[0, 10] / 1e3, color=GREY, lw=0.8, ls=(0, (1.5, 1.5)))
    ax.text(0.0015, g0[0, 10] / 1e3 * 1.07, "uncoupled cells", fontsize=6.3, color=GREY, ha="left")
    ax.errorbar(gpos[:, 0], gpos[:, 10] / 1e3,
                yerr=[(gpos[:, 10] - gpos[:, 13]) / 1e3, (gpos[:, 14] - gpos[:, 10]) / 1e3],
                fmt="o-", color=WARM, ms=3.4, mfc="white", mew=0.9, lw=1.1, elinewidth=0.7,
                capsize=1.5, label="voltage-dependent $g_{gj}$")
    ax.errorbar(const[:, 0], const[:, 10] / 1e3,
                yerr=[(const[:, 10] - const[:, 13]) / 1e3, (const[:, 14] - const[:, 10]) / 1e3],
                fmt="s", color=ACC, ms=3.0, mfc="white", mew=0.9, ls=(0, (4.5, 1.8)), lw=1.0,
                elinewidth=0.7, capsize=1.5, label="constant $g_{gj}$")
    ax.axvline(0.035, color="#999", lw=0.6, ls=(0, (1.5, 1.5)))
    ax.set_xlim(0, 0.097); ax.set_ylim(0, 24)
    ax.set_xlabel(r"gap-junction coupling  $g_{gj0}$  (mS cm$^{-2}$)")
    ax.set_ylabel("domain lifetime  (s)")
    ax.text(0.5, 0.93, r"$N_\mathrm{ch}=12$", transform=ax.transAxes, ha="center", fontsize=6.8)
    ax.legend(frameon=False, loc="center right", handlelength=2.0, fontsize=6.5,
              bbox_to_anchor=(1.03, 0.47), labelspacing=0.35)

    # ---- (f) basin depth: a_K alone ----------------------------------------
    ax = axs[5]
    ax.errorbar(AK[:, 0], AK[:, 9] / 1e3,
                yerr=[(AK[:, 9] - AK[:, 12]) / 1e3, (AK[:, 13] - AK[:, 9]) / 1e3],
                fmt="o-", color=WARM, ms=3.4, mfc="white", mew=0.9, lw=1.1, elinewidth=0.7,
                capsize=1.5)
    ax.axvline(0.0155, color=GREY, lw=0.7, ls=(0, (1.5, 1.5)))
    ax.text(0.0150, 12, "saddle-node\n$a_K^\\ast$", fontsize=6.3, color=GREY, ha="right",
            linespacing=1.2)
    ax.axvline(0.005, color="#999", lw=0.6, ls=(0, (1.5, 1.5)))
    ax.set_xlim(0, 0.0165); ax.set_ylim(0, 28)
    ax.set_xlabel(r"potassium leak  $a_K$  (mS cm$^{-2}$)")
    ax.set_ylabel("domain lifetime  (s)")
    ax.text(0.5, 0.93, r"$N_\mathrm{ch}=12$", transform=ax.transAxes, ha="center", fontsize=6.8)

    save(fig, "fig7_stochastic")


# =====================================================================
# Figure 5 -- cell-to-cell heterogeneity: the protectorate made visible
# =====================================================================
# heterogeneity.csv columns (Julia `het_row`):
#  0 s 1 draw 2 vdep 3 ggj0 4 contrast 5 contrast_driven 6 retained
#  7 fracdep_L 8 fracdep_R 9 sdV_L 10 sdV_R 11 gK_L 12 cvgK_L 13 gK_R 14 cvgK_R
#  15 gCl_L 16 cvgCl_L 17 gCl_R 18 cvgCl_R 19-22 cv(aK,bK,aCl,bCl) 23 frac mono
#  24 min gK 25 min gCl
DV_BRANCH = 75.255 - 27.187          # branch separation, mV
GCMAP = "viridis"


def _small_cbar(fig, ax, im, label, ticks=None, frac=0.9):
    pos = ax.get_position()
    cax = fig.add_axes([pos.x0 + pos.width * (1 - frac) / 2, pos.y0 - 0.045, pos.width * frac, 0.012])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=ticks)
    cb.ax.tick_params(labelsize=6.0, width=0.5, pad=1.5)
    cb.set_label(label, fontsize=6.5, labelpad=1.5)
    cb.outline.set_linewidth(0.5)
    return cb


def figure_heterogeneity():
    H = load("heterogeneity.csv")
    fig = plt.figure(figsize=(WIDE, 4.75))
    gs = fig.add_gridspec(1, 12, wspace=0.55, left=0.055, right=0.985, top=0.94, bottom=0.60)
    gs2 = fig.add_gridspec(1, 3, wspace=0.50, left=0.075, right=0.985, top=0.42, bottom=0.10)

    # ---- (a) maps at s = 0.10: input field, two conductance maps, voltage ----
    tag = "het010"
    maps = [("aK_field", r"mS cm$^{-2}$", GCMAP, None),
            ("gK_final", r"mS cm$^{-2}$", GCMAP, None),
            ("gCl_final", r"mS cm$^{-2}$", GCMAP, None),
            ("V_final", "mV", VCMAP, (-85, -20))]
    heads = [r"per-cell parameter $a_K$", r"conductance $g_K$", r"conductance $g_{\mathrm{Cl}}$",
             r"voltage $V_\mathrm{mem}$"]
    for k, (key, lab, cmap, lim) in enumerate(maps):
        ax = fig.add_subplot(gs[0, 3 * k:3 * k + 3])
        M = load(f"{key}_{tag}.csv")
        kw = dict(vmin=lim[0], vmax=lim[1]) if lim else {}
        im = ax.imshow(M, cmap=cmap, interpolation="nearest", **kw)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_linewidth(0.6)
        ax.axvline(5.5, color="w", lw=0.8, ls=(0, (2, 1.6)))
        ax.set_title(heads[k], fontsize=7.4, pad=3)
        if k == 0:
            ax.text(-0.22, 1.10, "(a)", transform=ax.transAxes, fontsize=8.5,
                    fontweight="bold", va="bottom")
            ax.set_ylabel(r"$s=0.10$", fontsize=7.4)
        fig.canvas.draw()
        _small_cbar(fig, ax, im, lab, ticks=[-80, -50, -20] if lim else None)

    axb = fig.add_subplot(gs2[0, 0])
    axc = fig.add_subplot(gs2[0, 1])
    axd = fig.add_subplot(gs2[0, 2])
    for ax, letter in zip((axb, axc, axd), "bcd"):
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.text(-0.24, 1.04, f"({letter})", transform=ax.transAxes, fontsize=8.5,
                fontweight="bold", va="bottom")

    gated = H[H[:, 2] == 1]
    S = np.unique(gated[:, 0])
    def agg(col, mask):
        v = [gated[mask & (gated[:, 0] == s), col] for s in S]
        return (np.array([np.median(x) for x in v]), np.array([x.min() for x in v]),
                np.array([x.max() for x in v]))
    allm = np.ones(len(gated), bool)

    # ---- (b) compression: conductance dispersion tracks s, voltage does not ----
    ax = axb
    ax.plot([0, 0.55], [0, 0.55], color="#bbb", lw=0.6, ls=(0, (1.5, 1.5)), zorder=0)
    for col, lab, c, mk, ls in ((14, r"$g_K$", "#7d2d18", "o", "-"),
                                (18, r"$g_{\mathrm{Cl}}$", "#e39b7f", "D", "-")):
        m, lo, hi = agg(col, allm)
        ax.errorbar(S, m, yerr=[m - lo, hi - m], fmt=mk + ls, color=c, ms=3.2, mfc="white",
                    mew=0.9, lw=1.0, elinewidth=0.6, capsize=1.5, label=f"CV of {lab}")
    m, lo, hi = agg(10, allm)
    ax.errorbar(S, m / DV_BRANCH, yerr=[(m - lo) / DV_BRANCH, (hi - m) / DV_BRANCH],
                fmt="s", color=ACC, ms=3.2, mfc="white", mew=0.9, ls=(0, (4.5, 1.8)), lw=1.0,
                elinewidth=0.6, capsize=1.5, label=r"SD of $V$ / branch separation")
    ax.set_xlim(-0.02, 0.55); ax.set_ylim(-0.02, 0.82)
    ax.set_xlabel("parameter spread  $s$  (CV)")
    ax.set_ylabel("cell-to-cell dispersion")
    ax.text(0.40, 0.355, "identity", fontsize=6.0, color="#999", ha="center", va="top", rotation=36)
    ax.legend(frameon=False, loc="upper left", handlelength=1.8, fontsize=6.5,
              labelspacing=0.35, bbox_to_anchor=(-0.02, 1.02))

    # ---- (c) retention vs spread: gated vs constant junctions ----------------
    ax = axc
    ax.axhline(0.5 * 47.5627, color=GREY, lw=0.6, ls=(0, (1.5, 1.5)))
    ax.text(0.10, 0.5 * 47.5627 - 1.2, "half contrast", fontsize=6.0, color=GREY, ha="left", va="top")
    series = ((1, 0.035, WARM, "o", "-", r"gated, $g_{gj0}=0.035$"),
              (0, 0.035, ACC, "s", (0, (4.5, 1.8)), r"constant, $0.035$"),
              (0, 0.020, "#7fa7c4", "^", (0, (1.5, 1.5)), r"constant, $0.020$"))
    for vd, g, c, mk, ls, lab in series:
        sub = H[(H[:, 2] == vd) & np.isclose(H[:, 3], g)]
        med = np.array([np.median(sub[sub[:, 0] == s, 4]) for s in S])
        lo = np.array([sub[sub[:, 0] == s, 4].min() for s in S])
        hi = np.array([sub[sub[:, 0] == s, 4].max() for s in S])
        ax.errorbar(S, med, yerr=[med - lo, hi - med], fmt=mk, color=c, ms=3.2, mfc="white",
                    mew=0.9, ls=ls, lw=1.0, elinewidth=0.6, capsize=1.5, label=lab)
        if vd == 1:
            nret = [int(sub[sub[:, 0] == s, 6].sum()) for s in S]
            for s, mval, k in zip(S, med, nret):
                if k < 24:          # all other spreads retain 24/24 (caption)
                    ax.text(s + 0.018, mval, f"{k}/24", fontsize=5.8, color=WARM, ha="left", va="center")
    ax.set_xlim(-0.02, 0.62); ax.set_ylim(-3, 68)
    ax.set_xlabel("parameter spread  $s$  (CV)")
    ax.set_ylabel("retained contrast  (mV)")
    ax.legend(frameon=False, loc="upper right", handlelength=2.0, fontsize=6.3, title="junctions",
              title_fontsize=6.3, labelspacing=0.35, bbox_to_anchor=(1.04, 1.04))

    # ---- (d) erosion = locally monostable cells ------------------------------
    ax = axd
    ax.plot([0, 0.5], [0, 0.5], color="#bbb", lw=0.6, ls=(0, (1.5, 1.5)), zorder=0)
    shades = {0.05: "#f2c9b8", 0.10: "#e39b7f", 0.20: WARM, 0.30: "#7d2d18", 0.50: "#3d1509"}
    for s in S:
        if s == 0:
            continue
        sub = gated[gated[:, 0] == s]
        ax.plot(sub[:, 23], 1 - sub[:, 7], "o", color=shades[float(round(s, 2))], ms=2.8,
                mfc="white", mew=0.8, label=f"$s={s:.2f}$")
    ax.set_xlim(-0.02, 0.5); ax.set_ylim(-0.02, 0.68)
    ax.set_xlabel("fraction of cells locally monostable")
    ax.set_ylabel("fraction of domain lost")
    ax.text(0.47, 0.485, "identity", fontsize=6.0, color="#999", ha="right", va="bottom", rotation=38)
    ax.legend(frameon=False, loc="upper left", handlelength=1.2, fontsize=6.3,
              labelspacing=0.3, bbox_to_anchor=(-0.02, 1.02), markerscale=1.0)
    save(fig, "fig5_heterogeneity")


# =====================================================================
# Figure 6 -- junctional gating kinetics: the gate must close before the
#             open junctions homogenize the lattice
# =====================================================================
def figure_junction_kinetics():
    K = load("junction_kinetics.csv")          # tau  ret8  written  ret32  wall  bulk
    W = load("junction_kinetics_window.csv")   # g    tau0  1s  5s
    C = load("coupling_sweep.csv")             # g    vdep  const
    fig = plt.figure(figsize=(WIDE, 3.0))
    gs = fig.add_gridspec(2, 3, hspace=0.12, wspace=0.42, width_ratios=[1.15, 1, 1],
                          left=0.075, right=0.985, top=0.93, bottom=0.15)
    axa = fig.add_subplot(gs[0, 0]); axb = fig.add_subplot(gs[1, 0], sharex=axa)
    axc = fig.add_subplot(gs[:, 1]); axd = fig.add_subplot(gs[:, 2])
    for ax in (axa, axb, axc, axd):
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    for ax, letter, y in ((axa, "a", 1.04), (axb, "b", 1.03), (axc, "c", 1.02), (axd, "d", 1.02)):
        ax.text(-0.25 if ax in (axa, axb) else -0.24, y, f"({letter})", transform=ax.transAxes,
                fontsize=8.5, fontweight="bold", va="bottom")

    taus = {0: ("instantaneous", WARM, "-"), 1000: (r"$\tau_{gj}=1$ s", "#e39b7f", "-"),
            2000: (r"$\tau_{gj}=2$ s", "#7d2d18", "-"), 5000: (r"$\tau_{gj}=5$ s", "#3d1509", "-")}
    # ---- (a) contrast, (b) wall-bond conductance over the protocol ----------
    for ax in (axa, axb):
        ax.axvspan(0.8, 1.4, color="#e9e3d8", lw=0)
    for tau, (lab, c, ls) in taus.items():
        tr = load(f"junction_trace_tau{tau:05d}.csv")
        t = tr[:, 0] / 1e3
        axa.plot(t, tr[:, 1] - tr[:, 2], color=c, lw=1.0, ls=ls, label=lab)
        axb.plot(t, tr[:, 3] / 0.035, color=c, lw=1.0, ls=ls)
    tr = load("junction_trace_constant.csv"); t = tr[:, 0] / 1e3
    axa.plot(t, tr[:, 1] - tr[:, 2], color=ACC, lw=1.0, ls=(0, (4.5, 1.8)), label="constant $g_{gj}$")
    axb.plot(t, tr[:, 3] / 0.035, color=ACC, lw=1.0, ls=(0, (4.5, 1.8)))
    axa.set_xlim(0, 9.4); axa.set_ylim(-5, 112); axb.set_ylim(-0.14, 1.08)
    axa.set_yticks([0, 40, 80]); axb.set_yticks([0, 0.5, 1.0])
    axb.text(1.1, -0.11, "stim", ha="center", va="center", fontsize=6.4, color=GREY)
    axa.set_ylabel("contrast  (mV)")
    axb.set_ylabel(r"wall-bond $g_{gj}/g_{gj0}$")
    axb.set_xlabel("time (s)")
    plt.setp(axa.get_xticklabels(), visible=False)
    axa.legend(frameon=False, loc="upper right", handlelength=1.8, fontsize=6.0,
               labelspacing=0.25, bbox_to_anchor=(1.04, 1.06), ncol=2, columnspacing=0.8)

    # ---- (c) written and retained contrast vs tau_gj ---------------------------
    ax = axc
    tau = K[:, 0]; pos = tau > 0
    xs = np.where(pos, tau / 1e3, 4e-3)                      # tau = 0 drawn at the left edge
    ax.plot(xs[pos], K[pos, 2], "s", color="#999", ms=3.0, mfc="white", mew=0.8, ls=(0, (1.5, 1.5)),
            lw=0.8, label="written (end of stimulus)")
    ax.plot(xs[pos], K[pos, 1], "o-", color=WARM, ms=3.2, mfc="white", mew=0.9, lw=1.0,
            label="retained (8 s later)")
    ax.plot(xs[~pos], K[~pos, 2], "s", color="#999", ms=3.0, mfc="white", mew=0.8)
    ax.plot(xs[~pos], K[~pos, 1], "o", color=WARM, ms=3.2, mfc="white", mew=0.9)
    ax.set_xscale("log"); ax.set_xlim(2.5e-3, 14); ax.set_ylim(-5, 90)
    ax.set_xticks([4e-3, 0.01, 0.1, 1, 10])
    ax.set_xticklabels(["0", "0.01", "0.1", "1", "10"])
    ax.axvline(6e-3, color="#ccc", lw=0.5)
    ax.axhline(0.5 * 47.5627, color=GREY, lw=0.6, ls=(0, (1.5, 1.5)))
    ax.text(0.0085, 0.5 * 47.5627 + 1.5, "half contrast", fontsize=6.0, color=GREY, ha="left", va="bottom")
    ax.axvspan(2.5, 3.0, color="#f1ede6", lw=0, zorder=0)
    ax.text(2.72, 62, r"$\tau_{gj}^\ast$", fontsize=6.8, color=GREY, ha="center")
    ax.set_xlabel(r"junctional time constant  $\tau_{gj}$  (s)")
    ax.set_ylabel("contrast  (mV)")
    ax.legend(frameon=False, loc="lower left", handlelength=1.8, fontsize=6.3,
              labelspacing=0.35, bbox_to_anchor=(-0.02, 0.02))

    # ---- (d) retention window narrows from above -----------------------------
    ax = axd
    ax.plot(W[:, 0], W[:, 1], "o-", color=WARM, ms=3.2, mfc="white", mew=0.9, lw=1.0, label="instantaneous gate")
    ax.plot(W[:, 0], W[:, 2], "D-", color="#e39b7f", ms=3.0, mfc="white", mew=0.9, lw=1.0, label=r"$\tau_{gj}=1$ s")
    ax.plot(W[:, 0], W[:, 3], "v-", color="#3d1509", ms=3.2, mfc="white", mew=0.9, lw=1.0, label=r"$\tau_{gj}=5$ s")
    ax.plot(C[:, 0], C[:, 2], "s", color=ACC, ms=3.0, mfc="white", mew=0.9, ls=(0, (4.5, 1.8)), lw=1.0,
            label="constant $g_{gj}$")
    ax.axvline(0.035, color="#999", lw=0.6, ls=(0, (1.5, 1.5)))
    ax.set_xlim(0, 0.21); ax.set_ylim(-3, 62)
    ax.set_xlabel(r"gap-junction coupling  $g_{gj0}$  (mS cm$^{-2}$)")
    ax.set_ylabel("retained contrast  (mV)")
    ax.legend(frameon=False, loc="upper right", handlelength=2.0, fontsize=6.3,
              labelspacing=0.35, bbox_to_anchor=(1.04, 1.03))
    save(fig, "fig6_junction_kinetics")


if __name__ == "__main__":
    import sys
    which = sys.argv[1:] or ["loop", "bifurcation", "lattice", "coupling", "heterogeneity",
                             "junction_kinetics", "stochastic"]
    for w in which:
        globals()[f"figure_{w}"]()
