# PLAN — Phase 0.5: the direction structure of the real problem (WL × baryons)

**Why this phase exists.** Stage-0 (`PLAN-stage0.md`, `RESULTS.md`) proved the method's
logic in the linear-Gaussian case and delivered its sharpest warning: overlap between
signal and counterterms must be computed **in the survey metric (N⁻¹ inner product)**,
never intuited — the "localized high-k" scheme was 99.7% degenerate with tilt. For real
weak lensing with baryonic feedback we do not know the direction structure; baryon
suppression is smooth and amplitude-like, so the toy's protected direction may be the
real problem's conceded one. This phase computes that structure — **no NPE, no training,
no networks** — using the gate-tested stage-0 machinery on realistic inputs. Its output
decides phase 1's shape and feeds thesis Chapter 4 directly.

**Stack:** numpy/scipy + the existing `eftsbi/` package (25 tests green — it is the
instrument; modifications need written justification in log/). CAMELS data at
`/project/rrg-lplevass/shared/CAMELS/` (CMD + Sims, 71G). Laptop/login-scale compute;
anything heavier goes through def-lplevass (CPU) per the login-node rule.

---

## FROZEN CORE — do not modify (pre-registered 2026-07-10)

### Inputs (realistic, replacing stage-0's synthetic instantiation)

- **Signal model:** Euclid-like tomographic band-power setup — C_ℓ bands, a Gaussian
  band-power covariance N from survey parameters (f_sky, n_gal, σ_ε, z-bins ≥ 3), and
  signal derivatives ∂C_ℓ/∂θ for θ = (Ω_m or S₈-like amplitude, n_s-like tilt, and one
  more direction, e.g. w or σ₈ split) from any standard means available (CAMB/CCL if
  installed; otherwise finite differences of an emulator or published fitting forms —
  the *choice* is free periphery, the *requirement* is a defensible ∂C_ℓ/∂θ with the
  chosen fiducial logged).
- **Baryon contamination family ũ:** at least TWO independent constructions —
  (a) measured: CAMELS CMD hydro-vs-Nbody (or equivalent) power suppression ratios
  mapped to C_ℓ bands (IllustrisTNG and SIMBA separately — sim-to-sim spread is part
  of the answer); (b) parametric: a BCM-style suppression curve over its plausible
  parameter range. Normalized to unit SNR (stage-0 convention: γ = total SNR).
- **Counterterm schemes C(Λ):** the three stage-0 schemes (bands m=2, m=4, derivative
  ladder) transplanted to ℓ-space, plus at least one scheme *designed to minimize
  survey-metric overlap with the signal span* (the stage-0 §design-consequence made
  concrete — construction free, objective frozen).

### Measurements (all closed-form via eftsbi/posterior.py)

- **M0.5-1 Overlap spectrum:** canonical correlations between span(S̃) and each
  counterterm scheme, and the contamination–signal overlap ‖P_S̃ũ‖ for every baryon
  template. The real-WL analog of stage-0's ω.
- **M0.5-2 Per-direction tolerances:** γ_max per θ-direction (bias ≤ 0.25σ, inflation
  ≤ 50% — stage-0 criteria, linearity in the bias threshold noted) as a function of Λ,
  for each scheme × each baryon template.
- **M0.5-3 Certificate blind spot:** the θ-share vs α-share decomposition of each
  baryon template (the two-line diagnostic) — how blind is the certificate to real
  baryons, quantitatively.
- **M0.5-4 Physical γ:** convert real baryon suppression amplitudes (CAMELS range) to
  γ in this survey setup — is the realistic contamination γ ~ 1 (joint window
  relevant) or γ ≫ 1 (direction-resolved story mandatory)?

### Pre-registered predictions

- **P14 (65%):** the amplitude-like direction is the MOST baryon-degenerate (toy
  structure inverts); the best-protected direction is a higher-derivative shape/tilt
  combination, with γ_max(protected)/γ_max(conceded) ≥ 10 for at least one scheme.
- **P15 (60%):** certificate blind spot: baryon templates have ‖P_S̃ũ‖² ≥ 0.5 (θ-fit
  absorbs the majority) for the standard schemes — confirming the stage-0 conditional
  form of the certificate claim on real inputs.
- **P16 (50%):** the overlap-minimizing scheme (frozen objective, free construction)
  improves the worst-direction γ_max by ≥2× over the transplanted stage-0 schemes.
- **P17 (70%):** realistic CAMELS-range baryon amplitudes sit at γ ≥ 3 in a Euclid-like
  setup — the joint window (γ ≲ 1) is NOT the operating regime; direction-resolved
  reporting is mandatory, vindicating the re-scoped pitch.

### Gate

- **G-0.5 (shapes phase 1, cannot kill):** if NO scheme yields any direction with
  γ_max ≥ realistic γ (everything conceded), phase 1 pivots to
  certificate-and-reporting only (honest widening + blind-spot declaration, no
  protection claim). Otherwise phase 1 = CAMELS NPE replication (Jeffrey+ 2109.10360
  baseline) + Λ-channel targeting the protectable directions found here.

### Out of scope

NPE/networks/training; map-level anything (band powers only); more than 3 θ-directions;
non-WL probes; modifying `eftsbi/` internals.

---

## FREE PERIPHERY

Survey-parameter choices (log them), C_ℓ derivative source, band count/range, BCM
parameterization, ℓ-space transplantation details of the schemes, the
overlap-minimizing construction, tomography depth. Validation: every new input matrix
(N, S̃, C, ũ) gets a sanity test (shapes, positive-definiteness, unit-SNR
normalization) before use; the existing 25-test suite must stay green untouched.

## Logging & deliverable

Standard discipline. Deliverable: `RESULTS-phase05.md` — the four measurements with
figures (overlap spectrum, per-direction γ_max vs Λ, blind-spot table, physical-γ
placement), P14–P17 verdicts, G-0.5 outcome, and a **thesis-ready paragraph + table**
(Chapter 4 consumption is an explicit deliverable, flagged as such). Written for the
reconvene; assumes PLAN.md, not the code.
