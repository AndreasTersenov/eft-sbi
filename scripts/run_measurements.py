"""Run measurements M1-M5 (PLAN.md) on the production stage-0 model.

Everything plotted here is an exact closed form whose machinery is validated by the
green test suite (gates 1-4 + machinery + measure smoke tests). Outputs:
results/M1..M5 png + results/summary.json.
"""
import json
import sys
from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from eftsbi.measure import (BIAS_CRIT, INFL_CRIT, cutoff_sweep,
                            frontier_scalars, in_span_contamination,
                            overlap_sweep, per_component_gamma_max,
                            signal_overlap, span_fraction, window_bounds,
                            window_mask)
from eftsbi.model import (BandScheme, LadderScheme, Model, band_scales,
                          bump_contamination, noise_sigma,
                          normalize_contamination, signal_matrix,
                          suppression_contamination)

RESULTS = ROOT / "results"

# validated light-mode categorical palette (dataviz skill), fixed order
C = ["#2a78d6", "#1baf7a", "#eda100", "#008300", "#4a3aa7", "#e34948"]
GRAY = "#767676"

plt.rcParams.update({
    "figure.facecolor": "white", "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.6,
    "font.size": 9.5, "axes.titlesize": 10, "lines.linewidth": 1.8,
    "legend.frameon": False,
})

# ---------------------------------------------------------------- configuration
N_BANDS, P = 40, 3
k = band_scales(N_BANDS, 0.02, 1.0)
S = signal_matrix(k, k_pivot=0.2, p=P)
nsig = noise_sigma(k, sigma_ref=0.3, slope=-0.5)
theta_star = np.array([0.8, -0.4, 0.15])

u_bump = normalize_contamination(bump_contamination(k, center=0.7, width=0.15), nsig)
u_sup = normalize_contamination(suppression_contamination(k, k_u=0.6), nsig)
model_bump = Model(k=k, S=S, nsig=nsig, u=u_bump, theta_star=theta_star)
model_sup = replace(model_bump, u=u_sup)

SCHEMES = {
    "bands_m2": BandScheme(k, k_floor=0.3, m=2, sigma_nat=0.5),
    "bands_m4": BandScheme(k, k_floor=0.3, m=4, sigma_nat=0.5),
    "ladder": LadderScheme(k, K=4, sigma_nat=0.5),
}
LAMS = np.geomspace(3.0, 0.05, 61)
GAMMAS_WIN = [1.0, 3.0, 5.0, 10.0]
THETA_NAMES = ["amp", "tilt", "run"]

# ------------------------------------------------------------------- sweeps
print("running cutoff sweeps ...")
sweeps = {}   # (scheme, contamination) -> sweep dict
models = {"bump": model_bump, "sup": model_sup}
for sname, scheme in SCHEMES.items():
    for cname, mod in models.items():
        sweeps[sname, cname] = cutoff_sweep(mod, scheme, LAMS)
    for cname, mod in models.items():   # in-span variants (P10a's favorable case)
        m_in = in_span_contamination(mod, scheme.B)
        sweeps[sname, cname + "_inspan"] = cutoff_sweep(m_in, scheme, LAMS)

windows = {}  # (scheme, contamination, gamma) -> (lo, hi, n) or None
for key, sw in sweeps.items():
    for g in GAMMAS_WIN:
        windows[key + (g,)] = window_bounds(LAMS, window_mask(sw, g))

frac = {(s, c): span_fraction(models[c], SCHEMES[s].B)
        for s in SCHEMES for c in models}

scalars = {key: frontier_scalars(sw, GAMMAS_WIN) for key, sw in sweeps.items()}

# p=2 sensitivity (drop the running direction; dim 2-3 both allowed by PLAN)
print("running p=2 sensitivity ...")
S2 = signal_matrix(k, k_pivot=0.2, p=2)
p2_sweeps, p2_scalars, p2_windows = {}, {}, {}
for cname, mod in models.items():
    m2p = Model(k=k, S=S2, nsig=nsig, u=mod.u, theta_star=theta_star[:2])
    for sname in ("bands_m2", "ladder"):
        sw = cutoff_sweep(m2p, SCHEMES[sname], LAMS)
        p2_sweeps[sname, cname] = sw
        p2_scalars[sname, cname] = frontier_scalars(sw, GAMMAS_WIN)
        for g in GAMMAS_WIN:
            p2_windows[sname, cname, g] = window_bounds(LAMS, window_mask(sw, g))

# certificate blind spot: how the theta-fit and the alpha-channel share the
# contamination at low cutoff (Lambda = 0.08), per contamination shape
from eftsbi.posterior import Posterior  # noqa: E402

blind = {}
for cname, mod in models.items():
    post = Posterior(mod, SCHEMES["bands_m2"].B, SCHEMES["bands_m2"].sigma(0.08))
    Sw = mod.S / mod.nsig[:, None]
    Phi = (SCHEMES["bands_m2"].B * SCHEMES["bands_m2"].sigma(0.08)[None, :]) / mod.nsig[:, None]
    blind[cname] = {
        "signal_overlap": round(signal_overlap(mod), 4),
        "alpha_share": round(float(np.linalg.norm(Phi @ (post.Wa @ (mod.u / mod.nsig)))), 3),
        "theta_share": round(float(np.linalg.norm(Sw @ post.bias(1.0))), 3),
    }

print("running M5 overlap sweep ...")
OMEGAS = np.linspace(0.02, 0.98, 33)
m5 = overlap_sweep(model_bump, OMEGAS, GAMMAS_WIN)

# ------------------------------------------------------------------- figures
def lam_axis(ax):
    ax.set_xscale("log")
    ax.set_xlim(LAMS.max(), LAMS.min())          # cutoff lowers to the right
    ax.set_xlabel(r"cutoff $\Lambda$  (lower $\rightarrow$ more conservative)")


# --- M1: bias vs cutoff -------------------------------------------------------
fig, axes = plt.subplots(2, 2, figsize=(9.6, 7.2))
GAMMA_SHOW = 3.0
for ax, sname in zip(axes[0], ["bands_m2", "ladder"]):
    for ci, cname in enumerate(["bump", "bump_inspan", "sup", "sup_inspan"]):
        sw = sweeps[sname, cname]
        ax.plot(LAMS, GAMMA_SHOW * sw["mahal_unit"], color=C[ci],
                label=cname.replace("_", " "))
        ax.plot(LAMS, GAMMA_SHOW * sw["r"], color=C[ci], ls=":", lw=1.2)
    ax.set_yscale("log")
    lam_axis(ax)
    ax.set_title(f"{sname}: bias significance, $\\gamma$={GAMMA_SHOW:g}"
                 "  (dotted: bound $\\gamma\\, r(\\Lambda)$)")
    ax.set_ylabel(r"$\|b\|_F$  [posterior $\sigma$]")
axes[0, 0].legend(fontsize=8, loc="lower left")

ax = axes[1, 0]
sw = sweeps["bands_m2", "bump"]
for i in range(P):
    ax.plot(LAMS, GAMMA_SHOW * np.abs(sw["unit_bias"][:, i]) / sw["sig"][:, i],
            color=C[i], label=THETA_NAMES[i])
ax.axhline(BIAS_CRIT, color=GRAY, ls="--", lw=1.0)
ax.text(LAMS.max() * 0.85, BIAS_CRIT * 1.1, "window criterion", color=GRAY, fontsize=8)
ax.set_yscale("log")
lam_axis(ax)
ax.set_title(r"bands_m2, bump: per-component $|b_i|/\sigma_i(\Lambda)$, $\gamma$=3")
ax.set_ylabel(r"bias / posterior $\sigma$")
ax.legend(fontsize=8, loc="lower left")

ax = axes[1, 1]
for si, sname in enumerate(SCHEMES):
    ax.plot(LAMS, sweeps[sname, "bump"]["r"], color=C[si], label=sname)
    ax.plot(LAMS, sweeps[sname, "sup"]["r"], color=C[si], ls="--", lw=1.2)
lam_axis(ax)
ax.set_title("absorption residual $r(\\Lambda)$ (solid: bump, dashed: suppression)")
ax.set_ylabel(r"$r(\Lambda)$")
ax.set_ylim(0, 1.05)
ax.legend(fontsize=8, loc="lower left")
fig.suptitle("M1 — bias vs cutoff (exact; bias is exactly linear in $\\gamma$)", y=1.0)
fig.tight_layout()
fig.savefig(RESULTS / "M1_bias_vs_cutoff.png", dpi=150)

# --- M2: trade-off frontier ---------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.2))
ax = axes[0]
sw = sweeps["bands_m2", "bump"]
worst_bias0 = np.max(np.abs(sw["unit_bias"]) / sw["sig0"][None, :], axis=1)
worst_infl = np.max(sw["sig"] / sw["sig0"][None, :] - 1.0, axis=1)
for gi, g in enumerate(GAMMAS_WIN):
    ax.plot(g * worst_bias0, worst_infl, color=C[gi], label=f"$\\gamma$={g:g}")
    ax.plot(g * worst_bias0[-1], worst_infl[-1], "o", color=C[gi], ms=5)
ax.axhline(INFL_CRIT, color=GRAY, ls="--", lw=1.0)
ymax = float(worst_infl.max()) * 1.15
ax.set_ylim(-0.2, ymax)
xs = np.linspace(0, ax.get_xlim()[1], 200)
ax.plot(xs, np.clip(xs / BIAS_CRIT - 1.0, None, ymax), color=GRAY, ls=":", lw=1.0)
ax.set_xlabel(r"worst-component $|b_i|/\sigma_i^{\rm noCT}$")
ax.set_ylabel(r"worst-component inflation $\sigma_i/\sigma_i^{\rm noCT}-1$")
ax.set_title("bands_m2, bump: frontier traced by $\\Lambda$ (dot = $\\Lambda_{\\min}$)\n"
             "(dashed: inflation cap; dotted: approx bias criterion)")
ax.set_xscale("log")
ax.legend(fontsize=8)

ax = axes[1]
rows, labels = [], []
for sname in ("bands_m2", "ladder"):
    for g in GAMMAS_WIN:
        rows.append(windows[sname, "bump", g])
        labels.append(f"p=3 {sname}, $\\gamma$={g:g}")
for sname in ("bands_m2", "ladder"):
    for g in GAMMAS_WIN:
        rows.append(p2_windows[sname, "bump", g])
        labels.append(f"p=2 {sname}, $\\gamma$={g:g}")
for yi, wb in enumerate(rows):
    if wb is not None:
        ax.plot([wb[0], wb[1]], [yi, yi], lw=5, color=C[yi % 4],
                solid_capstyle="butt")
        ax.plot([np.sqrt(wb[0] * wb[1])], [yi], ".", color=C[yi % 4], ms=6)
    else:
        ax.plot([LAMS.max() * 0.95], [yi], "x", color=GRAY, ms=5)
ax.set_yticks(range(len(rows)), labels, fontsize=7)
ax.set_xscale("log")
ax.set_xlim(LAMS.max(), LAMS.min())
ax.set_xlabel(r"admissible $\Lambda$ window, bump ($\times$ = empty)")
ax.set_title(f"windows: bias$\\leq${BIAS_CRIT:g}$\\sigma$ AND inflation$\\leq${INFL_CRIT:.0%}")
fig.tight_layout()
fig.savefig(RESULTS / "M2_frontier.png", dpi=150)

# --- M3: localized conservatism ------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.0))
sw = sweeps["bands_m2", "bump"]
ax = axes[0]
ax.plot(LAMS, sw["top1_frac"], color=C[0], label="top-1 eigvec")
ax.plot(LAMS, sw["top2_frac"], color=C[1], label="top-2 eigvecs")
ax.axhline(0.8, color=GRAY, ls="--", lw=1.0)
ax.text(LAMS.max() * 0.85, 0.815, "P10b threshold", color=GRAY, fontsize=8)
lam_axis(ax)
ax.set_ylim(0, 1.05)
ax.set_ylabel("fraction of tr(inflation)")
ax.set_title("bands_m2: inflation eigen-fractions ($\\sigma_0$-normalized coords)")
ax.legend(fontsize=8, loc="lower left")
ax = axes[1]
ax.plot(LAMS, sw["align"], color=C[0])
lam_axis(ax)
ax.set_ylim(0, 1.05)
ax.set_ylabel(r"$|\cos\angle|$")
ax.set_title("alignment of top inflation eigvec with predicted\n"
             f"S–C degenerate direction (span overlap $\\omega$={sw['overlap']:.3f})")
fig.tight_layout()
fig.savefig(RESULTS / "M3_anisotropy.png", dpi=150)

# --- M4: certificate ------------------------------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(12.8, 4.0))
sw = sweeps["bands_m2", "bump"]
wb3 = windows["bands_m2", "bump", 3.0]
lam_mid = float(np.sqrt(wb3[0] * wb3[1])) if wb3 else 0.3
mid_tag = "window" if wb3 else "bias-controlled"
lam_marks = [2.0, lam_mid, 0.08]
mark_names = [r"$\Lambda$=2.0 (too high)", f"$\\Lambda$={lam_mid:.2f} ({mid_tag})",
              r"$\Lambda$=0.08 (low)"]
gam_grid = np.linspace(0, 10, 41)
ax = axes[0]
for mi, lam in enumerate(lam_marks):
    slope = np.interp(np.log(lam), np.log(LAMS[::-1]), sw["track_slope"][::-1])
    ax.plot(gam_grid, gam_grid * np.sqrt(max(slope, 0.0)), color=C[mi],
            label=mark_names[mi])
ax.plot(gam_grid, gam_grid, color=GRAY, ls="--", lw=1.0, label="perfect tracking")
ax.set_xlabel(r"true contamination SNR $\gamma$")
ax.set_ylabel(r"certificate response $\sqrt{E_\gamma[q]-E_0[q]}$  [$\sigma$]")
ax.set_title("tracking: fitted discrepancy amplitude vs $\\gamma$")
ax.legend(fontsize=8)

ax = axes[1]
zmap = np.clip(gam_grid[None, :] ** 2 * sw["z_unit"][:, None], 0, None)  # (L, G)
pc = ax.pcolormesh(LAMS, gam_grid, zmap.T, cmap="Blues", shading="auto",
                   vmin=0, vmax=10)
ax.contour(LAMS, gam_grid, zmap.T, levels=[3.0], colors=[C[5]], linewidths=1.5)
if wb3:
    ax.axvline(wb3[0], color=C[1], lw=1.2, ls="--")
    ax.axvline(wb3[1], color=C[1], lw=1.2, ls="--")
ax.set_xscale("log")
ax.set_xlim(LAMS.max(), LAMS.min())
ax.set_xlabel(r"cutoff $\Lambda$")
ax.set_ylabel(r"$\gamma$")
ax.set_title("warning light: $z(\\gamma,\\Lambda)$, red contour $z$=3\n"
             "(aqua dashes: $\\gamma$=3 window)")
fig.colorbar(pc, ax=ax, label=r"$z$")

ax = axes[2]
ax.plot(LAMS, sweeps["bands_m2", "bump"]["track_slope"], color=C[0], label="bump")
ax.plot(LAMS, sweeps["bands_m2", "sup"]["track_slope"], color=C[2], label="suppression")
if wb3:
    ax.axvspan(wb3[0], wb3[1], color=C[1], alpha=0.15, label=r"$\gamma$=3 window")
lam_axis(ax)
ax.set_ylim(0, 1.05)
ax.set_ylabel("tracking slope  $dE[q]/d\\gamma^2$")
ax.set_title("certificate response slope (1 = full recovery)")
ax.legend(fontsize=8, loc="upper left")
fig.suptitle("M4 — certificate behavior (bands_m2)", y=1.02)
fig.tight_layout()
fig.savefig(RESULTS / "M4_certificate.png", dpi=150, bbox_inches="tight")

# --- M5: confounding map ---------------------------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(12.8, 4.0))
ax = axes[0]
for gi, g in enumerate(GAMMAS_WIN):
    ax.plot(m5["omegas"], m5["cost"][:, gi], color=C[gi], label=f"$\\gamma$={g:g}")
    if np.isfinite(m5["omega_star"][gi]):
        ax.plot(m5["omega_star"][gi], INFL_CRIT, "v", color=C[gi], ms=7)
ax.axhline(INFL_CRIT, color=GRAY, ls="--", lw=1.0)
ax.set_yscale("log")
ax.set_xlabel(r"S–C overlap $\omega$")
ax.set_ylabel("min inflation meeting bias criterion")
ax.set_title("cost of de-biasing vs overlap (markers: $\\omega^*$)")
ax.legend(fontsize=8, loc="upper left")

ax = axes[1]
ok = np.isfinite(m5["omega_star"])
ax.plot(np.asarray(GAMMAS_WIN)[ok], m5["omega_star"][ok], "o-", color=C[0])
ax.set_xlabel(r"contamination SNR $\gamma$")
ax.set_ylabel(r"$\omega^*$")
ax.set_ylim(0, 1.02)
ax.set_title("overlap threshold $\\omega^*(\\gamma)$ — the P10a deliverable")

ax = axes[2]
ax.plot(m5["omegas"], m5["corr_on"], color=C[0], label="max |corr($\\theta,\\alpha$)|")
ax.plot(m5["omegas"], m5["omegas"], color=GRAY, ls="--", lw=1.0, label=r"corr $=\omega$")
ax.set_xlabel(r"S–C overlap $\omega$")
ax.set_ylabel("posterior correlation, channel fully on")
ax.set_title("K&O confounding vs geometric overlap")
ax.legend(fontsize=8, loc="upper left")
fig.suptitle("M5 — confounding map (single template at controlled overlap; "
             "contamination fully absorbable)", y=1.02)
fig.tight_layout()
fig.savefig(RESULTS / "M5_confounding.png", dpi=150, bbox_inches="tight")

# ------------------------------------------------------------------- summary
def jw(wb):
    return None if wb is None else [round(wb[0], 4), round(wb[1], 4), wb[2]]


summary = {
    "config": {
        "n_bands": N_BANDS, "p": P, "k_range": [0.02, 1.0], "k_pivot": 0.2,
        "noise": {"sigma_ref": 0.3, "slope": -0.5}, "theta_star": theta_star.tolist(),
        "contaminations": {"bump": {"center": 0.7, "width": 0.15},
                           "sup": {"k_u": 0.6}},
        "schemes": {"bands_m2": {"k_floor": 0.3, "m": 2, "K": int(SCHEMES["bands_m2"].B.shape[1])},
                    "bands_m4": {"k_floor": 0.3, "m": 4},
                    "ladder": {"K": 4, "step": 2}},
        "sigma_nat": 0.5, "lambda_grid": [3.0, 0.05, 61],
        "criteria": {"bias": BIAS_CRIT, "inflation": INFL_CRIT},
    },
    "M1": {
        f"{s}|{c}": {
            "span_fraction": round(frac[s, c.replace('_inspan', '')], 4) if not c.endswith("inspan") else 1.0,
            "r_at_lam_min": round(float(sweeps[s, c]["r"][-1]), 4),
            "mahal_signif_gamma3_at_lam_min": round(float(3 * sweeps[s, c]["mahal_unit"][-1]), 4),
            "mahal_signif_gamma3_no_ct": round(float(3 * sweeps[s, c]["mahal_unit0"]), 3),
            "mahal_monotone_decreasing": bool(
                np.all(np.diff(sweeps[s, c]["mahal_unit"]) <= 1e-9)),
        }
        for s, c in sweeps
    },
    "M2_windows": {f"{s}|{c}|gamma={g:g}": jw(windows[s, c, g])
                   for (s, c, g) in windows},
    "M2_frontier_scalars": {
        f"{s}|{c}": {"A1": round(v["A1"], 4), "gamma_max": round(v["gamma_max"], 3),
                     "B_gamma3": (None if np.isinf(v["B"][3.0]) else round(v["B"][3.0], 3))}
        for (s, c), v in scalars.items()},
    "p2_sensitivity": {
        "windows": {f"{s}|{c}|gamma={g:g}": jw(p2_windows[s, c, g])
                    for (s, c, g) in p2_windows},
        "frontier_scalars": {
            f"{s}|{c}": {"A1": round(v["A1"], 4), "gamma_max": round(v["gamma_max"], 3)}
            for (s, c), v in p2_scalars.items()},
        "span_overlap_omega": {
            s: round(float(p2_sweeps[s, "bump"]["overlap"]), 4)
            for s in ("bands_m2", "ladder")},
    },
    "M2_gamma_max_per_component": {
        f"{s}|{c}": dict(zip(THETA_NAMES,
                             [round(float(x), 2) for x in per_component_gamma_max(sw)]))
        for (s, c), sw in sweeps.items() if not c.endswith("inspan")},
    "M4_blind_spot_lam0.08": blind,
    "M3": {
        "span_overlap_omega": round(float(sweeps["bands_m2", "bump"]["overlap"]), 4),
        "top1_frac_min": round(float(sweeps["bands_m2", "bump"]["top1_frac"].min()), 4),
        "top1_frac_median": round(float(np.median(sweeps["bands_m2", "bump"]["top1_frac"])), 4),
        "top2_frac_min": round(float(sweeps["bands_m2", "bump"]["top2_frac"].min()), 4),
        "align_median": round(float(np.median(sweeps["bands_m2", "bump"]["align"])), 4),
        "align_min": round(float(sweeps["bands_m2", "bump"]["align"].min()), 4),
    },
    "M4": {
        "lambda_marks": [round(x, 4) for x in lam_marks],
        "track_slope_at_marks_bump": [
            round(float(np.interp(np.log(l), np.log(LAMS[::-1]),
                                  sweeps["bands_m2", "bump"]["track_slope"][::-1])), 4)
            for l in lam_marks],
        "track_slope_at_marks_sup": [
            round(float(np.interp(np.log(l), np.log(LAMS[::-1]),
                                  sweeps["bands_m2", "sup"]["track_slope"][::-1])), 4)
            for l in lam_marks],
        "z_gamma3_max": round(float(9 * sweeps["bands_m2", "bump"]["z_unit"].max()), 2),
        "z_gamma3_at_marks": [
            round(float(9 * np.interp(np.log(l), np.log(LAMS[::-1]),
                                      sweeps["bands_m2", "bump"]["z_unit"][::-1])), 2)
            for l in lam_marks],
        "z_gamma3_max_sup": round(float(9 * sweeps["bands_m2", "sup"]["z_unit"].max()), 2),
    },
    "M5": {
        "gammas": GAMMAS_WIN,
        "omega_star": [None if not np.isfinite(x) else round(float(x), 3)
                       for x in m5["omega_star"]],
        "corr_on_at_omega_0.5": round(float(np.interp(0.5, m5["omegas"], m5["corr_on"])), 3),
        "corr_minus_omega_max_abs": round(float(np.max(np.abs(m5["corr_on"] - m5["omegas"]))), 4),
    },
}
(RESULTS / "summary.json").write_text(json.dumps(summary, indent=1))
print(json.dumps({k: v for k, v in summary.items() if k != "M1"}, indent=1))
print("wrote results/M1..M5 png + summary.json")
