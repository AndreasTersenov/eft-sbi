# PLAN — Stage-0 for EFT-structured misspecification-robust SBI

**Project claim (context):** simulation-based inference with a *separate* learned
discrepancy channel organized by EFT-style power counting (explicit cutoff Λ +
naturalness coefficient priors), such that posterior bias from unmodeled UV physics is a
controlled function of Λ, and the fitted discrepancy amplitude ships as a
misspecification certificate — "conservative only in the specific regions where we're
unsure, and in very particular ways." Testbed eventually: weak-lensing baryonic feedback
(Jeffrey et al. arXiv:2109.10360 as baseline; EFT mechanics from arXiv:2310.03741 and
arXiv:2510.18981). Background: `~/claude-notes/brainstorms/2026-07-09-dl-project-directions.md`
(§D6a, sim-to-real appendix, v2) and `...novelty-sweep-RESULTS.md` (§D6a). Verdict
2026-07-09: adjacent-open, least crowded survivor.

**Stage-0 purpose:** the project's central risk is Kennedy–O'Hagan confounding — the
discrepancy channel absorbing the signal. In a linear-Gaussian model this is exactly
analyzable. Derive it before building anything. Deliverable is algebra + numpy plots +
(hopefully) a theorem seed. No SBI pipeline, no neural networks.

---

## FROZEN CORE — do not modify (pre-registered 2026-07-09)

### The stage-0 model (linear-Gaussian analog of the full problem)

Data (a field or its band powers): d = S(θ) + C(α; Λ) + n, with
- S(θ): linear signal model, θ = "cosmology" (dim 2–3);
- C(α; Λ) = Σ_k α_k c_k, counterterm templates c_k supported at scales above cutoff Λ
  (e.g. high-k band templates with power-counting-scaled magnitudes), α given
  naturalness priors α_k ~ N(0, σ_k²(Λ)) with σ_k shrinking below the cutoff per the
  power counting;
- n: Gaussian noise with known covariance;
- TRUTH generated with UV contamination NOT in the span of {c_k} at low Λ (the analog of
  baryons the model doesn't know) — parameterize contamination amplitude γ.

Everything is Gaussian/linear → joint posterior over (θ, α) is closed-form for every
(Λ, γ). All questions below are exact computations, not simulations.

### Measurements

- **M1 — bias-vs-cutoff curve:** E[θ̂ − θ*] as a function of Λ at several contamination
  levels γ. The EFT logic predicts: bias decreases as Λ lowers (more scales handed to
  the counterterms), at the cost of variance. Verify shape, monotonicity, boundedness.
- **M2 — the trade-off frontier:** posterior std(θ) vs bias(θ) traced by Λ — the
  "conservatism dial." Identify whether a Λ window exists with (bias ≪ statistical
  error) AND (variance inflation ≤ ~50% vs the no-discrepancy model).
- **M3 — localized conservatism:** verify the variance inflation is anisotropic in
  θ-space — concentrated along directions degenerate with the counterterm templates —
  and quantify it (posterior covariance eigenstructure vs the S–C overlap). This is the
  design sentence turned into an equation.
- **M4 — certificate behavior:** the posterior on ||α|| vs (γ, Λ): does the fitted
  discrepancy amplitude track the true contamination (certificate informative), and
  does an anomalously LARGE ||α|| posterior flag "your cutoff is too high" (the
  misspecification warning light)?
- **M5 — confounding map:** the (θ, α) posterior correlation structure vs the geometric
  overlap between signal derivatives ∂S/∂θ and the counterterm span. This is the
  K&O-confounding quantification — where the method fundamentally cannot work.

### Pre-registered predictions

- **P10a (75%):** bias(Λ) is monotone decreasing (to zero) as Λ decreases, for
  contamination within the counterterm span's closure; a finite usable Λ window (M2)
  exists whenever the S–C overlap (M5) is below some threshold — the threshold is the
  deliverable.
- **P10b (60%):** variance inflation is strongly anisotropic (M3): ≥80% of the inflation
  in the 1–2 θ-directions most degenerate with the counterterms, near-zero elsewhere.
- **P10c (50% — the honest coin-flip):** the certificate (M4) remains informative
  (||α|| posterior tracks γ with usable SNR) even when contamination is only partially
  in the counterterm span — the realistic case.

### Kill / gate criteria

- **K-1 (project gate):** if in the LINEAR-GAUSSIAN BEST CASE no Λ window exists with
  acceptable bias AND retained constraining power except when S–C overlap ≈ 0 (i.e. the
  method only works when the problem was already easy), the EFT-structuring premise
  fails at its most favorable → STOP, report; reconvene decides (possible pivots:
  certificate-only framing, or different structuring than power counting).
- If P10a holds but P10c fails: project lives as a robustness method, but the
  "certificate" half of the pitch must be weakened honestly — report, reconvene.

### Out of scope for stage-0 (do NOT build)

Any NPE/flows/networks; CAMELS/real data; nonlinear simulators; the Jeffrey+ baseline
replication (that's phase 1, post-gate); literature deep-reads beyond what the analysis
itself needs.

---

## FREE PERIPHERY — implementer's choice

Exact template construction (band powers vs pixel-space), power-counting exponent
choices (try ≥2 schemes; sensitivity of conclusions to the scheme is itself reportable),
dimensionalities, numpy vs jax, symbolic checks (sympy welcome for the covariance
algebra). Validate the closed-form posterior code against a brute-force numerical
posterior on one small case before trusting any curve.

## Logging (required)

Same convention as sibling repos: `log/YYYY-MM-DD-<slug>.md`
(hypothesis → setup → expectation → result → updated belief). Final `RESULTS.md`:
the five measurement plots, P10a–c verdicts with numbers, gate status, the derived
overlap threshold, and — if alive — a half-page "theorem candidate" statement of the
bias-vs-cutoff bound in the linear case (the seed for the paper's formal result).
Written for a reconvene session that has read PLAN.md but not the code. Note: this
project interleaves with Andreas's thesis Chapter 4 — flag anything directly reusable
there.
