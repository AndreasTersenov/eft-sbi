# 2026-07-09 — stage-0: gates, exact machinery, M1–M5

## Hypothesis

The FROZEN-CORE linear-Gaussian model admits exact posteriors; the EFT logic
(P10a–c) can be checked by pure linear algebra. Expected going in: bias falls
monotonically as Λ drops (75%), inflation is anisotropic (60%), certificate stays
informative for partial-span contamination (50%).

## Setup

- Tests first: the four CLAUDE.md validation gates written red against a
  non-existent `eftsbi` package, then implemented to green (commit 9a02f12 → 509055a).
- Model instantiation (FREE PERIPHERY choices): n=40 log bands k∈[0.02,1], p=3
  signal (amp/tilt/running around pivot 0.2), noise std ∝ k^{-1/2} (high-k precise),
  contamination normalized to unit noise-metric norm so γ = total SNR. Two shapes:
  localized bump (k=0.7±0.15) and smooth baryon-like suppression. Three power-counting
  schemes: per-band templates with σ_i(Λ)=σ_nat(k_i/Λ)^m for m=2,4, and a derivative
  ladder (k/Λ)^{2(j+1)}, K=4. σ_nat=0.5.
- All posteriors via whitened thin-SVD blocks (stable from σ=0 to σ=∞; both Λ limits
  are exact instances of the same GLS-with-weight-M code path).
- Window criteria (my quantification of PLAN's words): max_i |b_i| ≤ 0.25 σ_i(Λ)
  AND max_i σ_i(Λ)/σ_i^{noCT} − 1 ≤ 0.5. Bias-threshold sensitivity is exactly
  linear (γ_max = bias_crit/A1), so any other reading rescales trivially.
- M5 implemented as the pure-geometry experiment: K=1 template at controlled overlap
  ω with span(S̃), contamination = the template itself (fully absorbable), prior
  width σ as the cutoff dial (all Λ-dependence enters through σ; K=1 makes σ ≡ dial).

## Surprises during validation (all resolved, none touching the algebra)

1. Gate-1 boundary check was mathematically unreachable (face max of a Gaussian at
   ±7σ is exactly −24.5, I had demanded < −40). Widened to ±9σ.
2. Gate-1 covariances disagreed at 1%: the ladder posterior is a thin ridge
   (k², k⁴ … templates near-collinear); an axis-aligned lattice undersamples
   transverse to it. Lattice moved to the posterior eigenbasis (density still
   evaluated mechanically from the model definition; coverage still asserted).
3. Gate-4 ladder Λ→0 convergence is set by Φ's smallest singular value (near-collinear
   columns), not the smallest column norm — Λ_lo lowered to 0.005 and a strict
   "deviation shrinks as Λ→0" assertion added.

## Results (full numbers in results/summary.json; figures results/M1–M5)

- **Bias–cutoff (M1):** ‖b‖_F falls by 2–3 decades as Λ drops; exactly → 0 for
  in-span contamination; floors at γ·r(0) for partial-span (r(0)=√(1−span fraction),
  verified: sup 0.0963 vs √(1−0.9907)). The Mahalanobis bias norm obeys the exact bound
  γ·r(Λ) with r(Λ) monotone — proved (derivation.md §4) and numerically confirmed.
- **Windows (M2):** joint window EMPTY for every scheme/contamination at γ ∈ {1,3,5,10}
  (p=3). γ_max = 0.67–0.94. At γ=3 the bias target forces 160–580% inflation. p=2:
  γ_max 0.74–1.07 (single-point windows at γ=1).
- **Why:** scheme span overlap ω = 0.976–0.9996 — ABOVE the M5 threshold ω*≈0.92.
  Self-consistent across M2/M5.
- **Localized conservatism (M3):** 91–100% of inflation in the top eigvec (≥99.97% in
  top two), aligned with the predicted S–C degenerate direction (median |cos|=0.9997).
  Per-direction windows: amp tolerates γ≈450 (bump, bands_m2) / 2.7 (sup) while
  tilt dies at γ≈0.9. The design sentence is TRUE per-direction and that is exactly
  what kills the joint window.
- **Certificate (M4):** tracking slope 0.81–0.91 in the low-Λ regime for the bump, but
  0.09–0.11 for the suppression: the suppression is 99.94% inside the SIGNAL span, the
  θ-fit absorbs 67% of it and the certificate never sees it. Warning light z=3 needs
  γ ≳ 5.6 (bump; never fires for sup at γ≤10 within this Λ grid).
- **Confounding map (M5):** de-biasing cost rises steeply with ω; ω*(γ≥3)=0.92
  (γ=1: ≥0.98, grid-censored). Fully-on |corr(θ,α)| grows with ω, below the corr=ω line.

## Updated belief

- P10a: monotonicity/boundedness exactly right, and the threshold deliverable exists
  (ω*≈0.92) — but realistic smooth-signal geometries sit above it, so the JOINT
  window story only holds for γ ≲ 1.
- P10b: confirmed, stronger than predicted.
- P10c: the honest coin flip resolved to "depends on the right variable": certificate
  informativeness is governed by contamination-vs-SIGNAL-span overlap, not by the
  counterterm span fraction. Signal-mimicking contamination is the blind spot.
- K-1: NOT triggered in its strict wording (windows exist for ω up to 0.92, far from
  "only when overlap ≈ 0") — but the viable framing shifts from "global robustness
  dial" to "direction-resolved conservatism + certificate with a declared blind spot".
  Details and verdicts in RESULTS.md.
