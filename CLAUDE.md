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

## Git discipline (decided 2026-07-09)

- **Commit after every meaningful unit**: a validated estimator, a completed measurement
  grid, a log entry, a RESULTS.md section. WIP commits are fine; uncommitted work at
  session end is not.
- **Push after committing** if a remote is configured (`git remote -v`) — currently
  local-only; Andreas is setting up SSH auth + private GitHub remotes. Never force-push;
  never rewrite pushed history.
- Worktrees: NOT used in stage-0 (one sequential agent per repo). They become the tool in
  the toy phase for parallel variant exploration (note: local-only repos need
  `worktree.baseRef: "head"` since there is no origin/HEAD yet).

## Backpressure (non-negotiable)

- **Tests-first**: before implementing any estimator, write its validation test in
  `tests/`. A Stop hook (`.claude/settings.json`) runs pytest and blocks session
  completion while tests fail — this is deliberate; fix or xfail-with-justification.
- A number plotted or written into RESULTS.md whose validation test is not green does
  not exist.
- Validation gates for THIS repo:
  1. Closed-form posterior equals brute-force grid posterior on a small case (tolerance test).
  2. Zero contamination (gamma=0) yields bias consistent with zero.
  3. Counterterm span orthogonal to signal derivatives yields zero theta-alpha posterior correlation.
  4. Lambda->inf recovers the no-counterterm posterior; Lambda->0 approaches the unstructured maximal-flexibility limit.

## Compact instructions

When compacting, preserve: modified file paths, test commands and their latest status,
the measurement/grid currently running, SLURM job IDs, and any deviation-from-PLAN notes.

## Stack (decided 2026-07-09 — binds from phase 1; stage-0 numpy/scipy code stands as-is)

Phase 1 rides the thesis Chapter-4 lineage: JAX + **jaxili / sbi_lens** for NPE, with
the stage-0 `eftsbi/posterior.py` GLS machinery kept as the exact-reference oracle.
General portfolio stack: blackjax / distrax / flax-or-equinox / optax; numpy boundaries
to any torch tooling.

## Login-node rule (post-stage-0)

Login node = tests and short validation runs only. Anything beyond ~1 core-minute goes
through SLURM (sbatch/salloc, account rrg-lplevass; rorqual-jobs skill first).
Note: remotes are live on GitHub (private) — push after every commit; earlier
"local-only" notes above are outdated.

## Scripted-edit rule (added 2026-07-10 after three silent no-op edits)

Every scripted find/replace (sed/python -c/etc.) must be followed by a grep verifying
the change landed (and, for outputs, a check that results are not byte-identical to the
prior run when a change was intended). Silent no-ops corrupt attribution.
