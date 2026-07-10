"""Phase 0.5 production run: M0.5-1 .. M0.5-4 on the Euclid-like x CAMELS setup.

Meant to run under SLURM (scripts/sbatch_phase05.sh) per the login-node rule;
CAMB products are disk-cached so re-runs are cheap. Outputs:
results/phase05_*.png + results/phase05_summary.json.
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

from eftsbi.geometry import canonical_correlations
from eftsbi.measure import cutoff_sweep, frontier_scalars, signal_overlap
from eftsbi.posterior import Posterior, no_ct_posterior
from phase05.baryons import bcm_ratio, ratio_interpolator, read_suite_ratios
from phase05.cls import ClEngine, FIDUCIAL, flatten_band_major
from phase05.measure05 import blind_spot, directional_sweep
from phase05.schemes import PCAScheme, make_ell_scheme
from phase05.survey import (Survey, build_whitened_model, ell_bands,
                            knox_covariance, pair_indices, shape_noise, whitener)

RESULTS = ROOT / "results"
DATA = ROOT / "data" / "camels_pk"
THETA = ["Om", "s8", "ns"]
C = ["#2a78d6", "#1baf7a", "#eda100", "#008300", "#4a3aa7", "#e34948"]
GRAY = "#767676"
plt.rcParams.update({
    "figure.facecolor": "white", "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.6,
    "font.size": 9.5, "axes.titlesize": 10, "lines.linewidth": 1.8,
    "legend.frameon": False,
})

# ------------------------------------------------------------------ inputs
print("=== building survey inputs (CAMB cached after first run)")
sv = Survey()
eng = ClEngine(sv)
pairs = pair_indices(sv.nbins)
_, centers, _ = ell_bands(sv)
ell_index = np.repeat(centers, len(pairs))

cl_fid = eng.cl_bands(FIDUCIAL)                       # (npairs, nbands)
flat_fid = flatten_band_major(cl_fid)
S_raw = eng.signal_matrix(FIDUCIAL)
cov = knox_covariance(cl_fid, shape_noise(sv), sv)
Linv = whitener(cov)

# ------------------------------------------------------------------ templates
print("=== building baryon templates")


def u_from_ratio(fn):
    return flatten_band_major(eng.cl_bands(FIDUCIAL, fn)) - flat_fid


u_raw, groups = {}, {}
for suite, tag in [("IllustrisTNG", "TNG"), ("SIMBA", "SIMBA")]:
    k, zs, R = read_suite_ratios(DATA, suite, "CV")
    u_raw[f"{tag}_CV_mean"] = u_from_ratio(ratio_interpolator(k, zs, R.mean(axis=0)))
    groups[f"{tag}_CV_mean"] = "mean"
    for i in range(R.shape[0]):
        u_raw[f"{tag}_CV_{i}"] = u_from_ratio(ratio_interpolator(k, zs, R[i]))
        groups[f"{tag}_CV_{i}"] = f"{tag}_CV"
    k1, z1, R1, names = read_suite_ratios(DATA, suite, "1P", return_names=True)
    for i, nm in enumerate(names):
        u_raw[f"{tag}_{nm}"] = u_from_ratio(ratio_interpolator(k1, z1, R1[i]))
        groups[f"{tag}_{nm}"] = f"{tag}_1P"
for A in (0.1, 0.2, 0.3):
    for ks in (2.0, 5.0, 10.0):
        nm = f"BCM_A{A:g}_ks{ks:g}"
        u_raw[nm] = u_from_ratio(bcm_ratio(A, ks, 3.0))
        groups[nm] = "BCM"

gamma_phys = {nm: float(np.linalg.norm(Linv @ u)) for nm, u in u_raw.items()}

base = build_whitened_model(cov, S_raw, u_raw["TNG_CV_mean"], ell_index,
                            theta_star=[FIDUCIAL[t] for t in THETA])
models = {nm: replace(base, u=(Linv @ u) / np.linalg.norm(Linv @ u))
          for nm, u in u_raw.items()}

# ------------------------------------------------------------------ schemes
print("=== schemes")
schemes = {n: make_ell_scheme(n, sv, base, cov=cov)
           for n in ("bands_m2", "bands_m4", "ladder")}
family = np.stack([models[nm].u for nm in u_raw], axis=1)
schemes["pca"] = PCAScheme(family, base.k, var_target=0.95)
print(f"    PCA: K={schemes['pca'].B.shape[1]}, captured={schemes['pca'].captured:.4f}")

# ------------------------------------------------------------------ M0.5-1 overlaps
overlap_spec = {n: canonical_correlations(base.S, sch.B, base.nsig)[:3].tolist()
                for n, sch in schemes.items()}
sig_overlap = {nm: signal_overlap(m) for nm, m in models.items()}

# ------------------------------------------------------------------ M0.5-2 sweeps
print("=== gamma_max sweeps")
LAMS = np.geomspace(1e5, 100.0, 61)
REPS = ["TNG_CV_mean", "SIMBA_CV_mean", "BCM_A0.2_ks5", "TNG_1P_p4_2", "SIMBA_1P_p4_2"]

# conceded/protected directions per scheme (from the sigma0-normalized inflation
# with the channel strongly on; independent of the contamination template)
ref = no_ct_posterior(base)
sig0 = np.sqrt(np.diag(ref.theta_cov))
extra_dirs = {}
for n, sch in schemes.items():
    post = Posterior(base, sch.B, sch.sigma(300.0))
    infl_z = (post.theta_cov - ref.theta_cov) / np.outer(sig0, sig0)
    evals, evecs = np.linalg.eigh(infl_z)
    extra_dirs[n] = {"conceded": evecs[:, -1], "protected": evecs[:, 0]}

gmax = {}       # (scheme, template) -> {name: envelope}, plus curves for figures
curves = {}
joint = {}
for n, sch in schemes.items():
    for nm in REPS:
        dirs = np.column_stack([np.eye(3),
                                extra_dirs[n]["conceded"], extra_dirs[n]["protected"]])
        ds = directional_sweep(models[nm], sch, LAMS, dirs)
        labels = THETA + ["conceded", "protected"]
        gmax[n, nm] = dict(zip(labels, [float(x) for x in ds["envelope"]]))
        curves[n, nm] = ds
        sw = cutoff_sweep(models[nm], sch, LAMS)
        joint[n, nm] = frontier_scalars(sw, gammas=[1.0, 3.0])

# simultaneous windows: a direction is only operationally protected if it
# tolerates EVERY plausible feedback shape at the SAME cutoff — per-template
# envelopes can ride bias zero-crossings at template-specific Lambda
DIR_LABELS = THETA + ["conceded", "protected"]
gmax_sim = {}
for n in schemes:
    stack = np.stack([curves[n, nm]["gmax"] for nm in REPS])   # (ntmpl, ndir, L)
    sim_curve = stack.min(axis=0)                              # (ndir, L)
    env = sim_curve.max(axis=1)
    lam_star = LAMS[sim_curve.argmax(axis=1)]
    gmax_sim[n] = {lab: {"gamma_max": float(env[d]), "lambda_star": float(lam_star[d])}
                   for d, lab in enumerate(DIR_LABELS)}

# operational safety factor: at a common Lambda, each template judged at ITS OWN
# physical amplitude — safety = min over Lambda of max over templates of
# gamma_phys(t) / gamma_max(t, e, Lambda); <= 1 means the direction is genuinely
# protectable against the whole plausible feedback family as realized in nature
safety = {}
for n in schemes:
    for d, lab in enumerate(DIR_LABELS):
        ratios = np.stack([gamma_phys[nm] / np.maximum(curves[n, nm]["gmax"][d], 1e-12)
                           for nm in REPS])
        worst = ratios.max(axis=0)
        i = int(worst.argmin())
        safety[n, lab] = {"safety": float(worst[i]), "lambda_star": float(LAMS[i])}

# ------------------------------------------------------------------ M0.5-3 blind spot
print("=== blind spot")
BS_LAM = 150.0
BS_TEMPLATES = REPS + ["TNG_1P_p3_0", "BCM_A0.3_ks2"]
blind = {n: {nm: blind_spot(models[nm], schemes[n], BS_LAM) for nm in BS_TEMPLATES}
         for n in ("bands_m2", "pca")}

# ------------------------------------------------------------------ M0.5-4 physical gamma
fam_stats = {}
for fam in ("TNG_CV", "SIMBA_CV", "TNG_1P", "SIMBA_1P", "BCM"):
    g = np.array([gamma_phys[nm] for nm in gamma_phys if groups[nm] == fam])
    fam_stats[fam] = {"n": int(g.size), "min": float(g.min()),
                      "median": float(np.median(g)), "max": float(g.max())}

# ------------------------------------------------------------------ figures
print("=== figures")
fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.0))
ax = axes[0]
for si, (n, spec) in enumerate(overlap_spec.items()):
    ax.plot(np.arange(1, len(spec) + 1) + 0.06 * si, spec, "o-", color=C[si], label=n)
ax.set_xticks([1, 2, 3])
ax.set_xlabel("canonical mode")
ax.set_ylabel(r"canonical correlation $\rho_k$")
ax.set_ylim(0, 1.05)
ax.set_title("M0.5-1a: signal–counterterm overlap spectrum")
ax.legend(fontsize=8, loc="lower left")
ax = axes[1]
fams = ["TNG_CV", "SIMBA_CV", "TNG_1P", "SIMBA_1P", "BCM"]
for fi, fam in enumerate(fams):
    vals = [sig_overlap[nm] for nm in sig_overlap if groups[nm] == fam]
    ax.plot(np.full(len(vals), fi) + np.linspace(-0.15, 0.15, len(vals)), vals,
            ".", color=C[fi], ms=7)
ax.set_xticks(range(len(fams)), fams, fontsize=8)
ax.set_ylabel(r"$\|P_{\tilde S}\,\hat u\|$")
ax.set_ylim(0, 1.05)
ax.set_title("M0.5-1b: contamination–signal overlap (blind-spot driver)")
fig.tight_layout()
fig.savefig(RESULTS / "phase05_M1_overlaps.png", dpi=150)

fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.2), sharey=True)
for ax, n in zip(axes, ("bands_m2", "pca")):
    ds = curves[n, "TNG_CV_mean"]
    for d, lab in enumerate(THETA + ["conceded", "protected"]):
        ax.plot(ds["lams"], np.maximum(ds["gmax"][d], 1e-3), color=C[d], label=lab)
    ax.axhline(gamma_phys["TNG_CV_mean"], color=GRAY, ls="--", lw=1.2)
    ax.text(200, gamma_phys["TNG_CV_mean"] * 1.15, r"$\gamma_{\rm phys}$(TNG mean)",
            color=GRAY, fontsize=8)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(LAMS.max(), LAMS.min())
    ax.set_xlabel(r"cutoff $\Lambda_\ell$ (lower $\to$ more conservative)")
    ax.set_title(f"M0.5-2: per-direction $\\gamma_{{\\max}}(\\Lambda)$ — {n}")
axes[0].set_ylabel(r"$\gamma_{\max}$")
axes[0].legend(fontsize=8, loc="upper left")
fig.tight_layout()
fig.savefig(RESULTS / "phase05_M2_gamma_max.png", dpi=150)

fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.2), sharey=True)
x = np.arange(len(BS_TEMPLATES))
for ax, n in zip(axes, ("bands_m2", "pca")):
    a = [blind[n][nm]["alpha_share"] for nm in BS_TEMPLATES]
    t = [blind[n][nm]["theta_share"] for nm in BS_TEMPLATES]
    ax.bar(x - 0.18, a, 0.34, color=C[0], label=r"$\alpha$-share (certificate sees)")
    ax.bar(x + 0.18, t, 0.34, color=C[2], label=r"$\theta$-share (blind)")
    ax.set_xticks(x, BS_TEMPLATES, rotation=30, ha="right", fontsize=7)
    ax.set_title(f"M0.5-3: who absorbs the baryons — {n} ($\\Lambda_\\ell$={BS_LAM:g})")
axes[0].set_ylabel("share of unit-SNR contamination")
axes[0].legend(fontsize=8)
fig.tight_layout()
fig.savefig(RESULTS / "phase05_M3_blind_spot.png", dpi=150)

fig, ax = plt.subplots(figsize=(7.6, 4.2))
for fi, fam in enumerate(fams):
    vals = [gamma_phys[nm] for nm in gamma_phys if groups[nm] == fam]
    ax.plot(vals, np.full(len(vals), fi) + np.linspace(-0.12, 0.12, len(vals)),
            ".", color=C[fi], ms=7)
best_sim = max(v["gamma_max"] for d in gmax_sim.values() for v in d.values()
               if np.isfinite(v["gamma_max"]))
ax.axvline(1.0, color=GRAY, ls=":", lw=1.2)
ax.text(1.02, 4.4, r"joint-window regime $\gamma\sim1$", fontsize=8, color=GRAY)
ax.axvline(best_sim, color=C[3], ls="--", lw=1.2)
ax.text(best_sim * 1.05, 0.2, "best family-simultaneous\n" r"$\gamma_{\max}$ (PCA, $\sigma_8$)",
        fontsize=8, color=C[3])
ax.set_xscale("log")
ax.set_yticks(range(len(fams)), fams)
ax.set_xlabel(r"physical contamination SNR $\gamma$ (Euclid-like)")
ax.set_title("M0.5-4: where real baryons sit")
fig.tight_layout()
fig.savefig(RESULTS / "phase05_M4_physical_gamma.png", dpi=150)

# ------------------------------------------------------------------ summary
summary = {
    "config": {
        "survey": vars(sv) if not hasattr(sv, "__dict__") else
                  {f: getattr(sv, f) for f in sv.__dataclass_fields__},
        "fiducial": FIDUCIAL, "theta": THETA, "n_d": int(base.k.size),
        "lambda_grid": [float(LAMS.max()), float(LAMS.min()), len(LAMS)],
        "pca": {"K": int(schemes["pca"].B.shape[1]),
                "captured": round(schemes["pca"].captured, 4)},
        "blind_spot_lambda": BS_LAM,
    },
    "M051_overlap_spectrum": {n: [round(v, 4) for v in s]
                              for n, s in overlap_spec.items()},
    "M051_signal_overlap_by_family": {
        fam: {"min": round(min(v), 4), "median": round(float(np.median(v)), 4),
              "max": round(max(v), 4)}
        for fam in fams
        for v in [[sig_overlap[nm] for nm in sig_overlap if groups[nm] == fam]]},
    "M052_gamma_max": {f"{n}|{nm}": {k: (round(v, 3) if np.isfinite(v) else None)
                                     for k, v in gm.items()}
                       for (n, nm), gm in gmax.items()},
    "M052_joint": {f"{n}|{nm}": {"gamma_max": round(js["gamma_max"], 3)}
                   for (n, nm), js in joint.items()},
    "M052_gamma_max_simultaneous": {
        n: {lab: {"gamma_max": (round(v["gamma_max"], 3)
                                if np.isfinite(v["gamma_max"]) else None),
                  "lambda_star": round(v["lambda_star"], 1)}
            for lab, v in d.items()}
        for n, d in gmax_sim.items()},
    "M052_safety_factor": {
        f"{n}|{lab}": {"safety": round(v["safety"], 3),
                       "lambda_star": round(v["lambda_star"], 1)}
        for (n, lab), v in safety.items()},
    "M053_blind_spot": {n: {nm: {k: round(v, 4) for k, v in bs.items()}
                            for nm, bs in d.items()} for n, d in blind.items()},
    "M054_gamma_phys": {"families": fam_stats,
                        "means": {nm: round(gamma_phys[nm], 2)
                                  for nm in ("TNG_CV_mean", "SIMBA_CV_mean")}},
}
(RESULTS / "phase05_summary.json").write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
print("done.")
