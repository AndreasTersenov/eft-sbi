# eft-sbi

Can a learned discrepancy channel structured by EFT power counting (explicit cutoff +
naturalness priors) make simulation-based inference robust to unmodeled physics while
staying conservative only where the model is actually unsure — with the fitted
discrepancy amplitude as a misspecification certificate?

Current phase: **stage-0** (linear-Gaussian analytic study of the bias-vs-cutoff curve,
localized conservatism, and Kennedy–O'Hagan confounding — closed-form, no networks).
See `PLAN.md`; findings in `RESULTS.md` (measurements complete 2026-07-09, K-1 gate
not triggered; verdicts P10a/b/c inside). Tests: `.venv/bin/python -m pytest tests/`.
