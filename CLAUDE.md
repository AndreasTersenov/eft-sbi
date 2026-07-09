# CLAUDE.md — eft-sbi

Stage-0 analytic study for the EFT-structured misspecification-robust SBI project (D6a).
Read `PLAN.md` first, always. Wider context (only if needed):
`~/claude-notes/brainstorms/2026-07-09-dl-project-directions.md` (§D6a + sim-to-real
appendix) and `...novelty-sweep-RESULTS.md` (§D6a).

## Hard rules

- `PLAN.md` "FROZEN CORE" (model, measurements, predictions, gates) is immutable in this
  session. Objections go to `log/` and `RESULTS.md`, not into silent redesign.
  Implementation details are yours.
- This is an exact-computation study: every closed-form result gets validated against a
  brute-force numerical posterior on a small case before any curve is trusted.
- No neural networks, no simulators, no real data in this phase.

## Environment & conventions

- Rorqual, but stage-0 is laptop-scale: numpy/scipy (+ sympy if useful). No SLURM
  needed. Plots/summaries → in-repo `results/`.
- Log format: `log/YYYY-MM-DD-<slug>.md`, hypothesis → setup → expectation → result →
  updated belief. Commit early and often; local-only repo (no remote yet).
- The math should be written up as it's derived (a `notes/derivation.md` with the
  posterior algebra) — the theorem-candidate deliverable depends on it.
