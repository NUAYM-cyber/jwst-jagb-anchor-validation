# Continuing this research: next steps

This note is for a researcher who wants to build on the anchor, validation, and H0-gate analysis. Read the `README.md` first for scope and data terms.

## Where this repository leaves off

- The NGC 4258 maser anchor is applied canonically as mu = 29.397 +/- 0.032 mag (Reid et al. 2019, as adopted in the 2026 Local Distance Network report). Two individual-component reanalysis endpoints, 6.7 Mpc (mu = 29.130) and 8.1 Mpc (mu = 29.542), are refitted as **separate** fixed-anchor stress cases in `results/anchor_sensitivity.csv`. They shift host moduli by about -0.27 mag and +0.14 mag respectively. They are never blended into a Gaussian anchor error.
- Validation **fails** the working thresholds (R-hat < 1.01, bulk ESS >= 400, zero divergences): max R-hat 1.10, minimum bulk ESS 25, two divergences (`results/validation_report.json`). The 100-replicate injection test fixes the LF shape, so it checks the conditional likelihood and prior arithmetic only; it is not full hierarchical recovery.
- The Stage 12 gate is `NO_GO_TRACK_A` (`results/h0_gate.json`): no validated AST completeness grids, no host-selection function, and no matched SN Ia likelihood with full covariance, standardisation, Hubble-flow sample, and survey-selection corrections. No H0 posterior exists in this work, and none should be manufactured by converting distance shifts.

## What would have to change to go further

1. **Converge the fits.** Rerun the joint model with longer sampling until R-hat, ESS, and divergence criteria pass per parameter. Until then every posterior here is exploratory.
2. **Obtain the missing selection data.** Raw DOLPHOT AST injection/recovery records, parent detection lists, field identifiers, and the candidate-level host-selection frame (see the companion catalogue-audit repository). With those, fit `C(m, colour, position)` and a host-selection model instead of conditioning on fixed cuts and targets.
3. **Validate honestly.** Replace the fixed-shape injection test with full hierarchical recovery (unknown LF shape, realistic photometric errors), and add field-level checks once field IDs exist. The current leave-one-galaxy-out table is descriptive only.
4. **Build the SN Ia side properly before any H0 step.** That means a matched likelihood with full covariance, light-curve standardisation, a Hubble-flow sample, and survey-selection corrections. The Pantheon+SH0ES release is a starting reference, not a substitute for this work.
5. **Resolve the anchor question with evidence.** If the 6.7 vs 8.1 Mpc component cases are to be combined, that requires a defensible model of component selection/cadence systematics, not an ad-hoc average.

## Practical guidance

- Download `JAGB_Stars.csv` from Zenodo 10666761 into `data/` and confirm the frozen counts in `src/model_common.py` (Stage 10/11 raise an error on mismatch). Stage 11 also reads `results/prior_mcmc_diagnostics.csv` from the companion prior-sensitivity repository and `results/completeness_audit.json` from the companion catalogue-audit repository; copy those two files into `results/` first, or expect a clear file-not-found error naming the missing file.
- Run, from the repository root: `python src/stage10_anchor_calibration.py`, then `python src/stage11_validation.py`, then `python src/stage12_h0_gate.py`. Use Python 3.15 with the pinned `requirements.txt`; keep chains=2, cores=1 on low-memory machines and save traces to NetCDF immediately.
- Stage 10/11/12 rewrite their `docs/` notes when run. If you rerun, check `git diff` afterwards and keep any wording changes deliberate.
- Do not overwrite the included traces without a logged reason. Log commands, seeds, and exit codes under `logs/` (no credentials or temporary URLs).
- Keep GO-1685 and CCHP photometry separate. Cite the data releases and this repository separately; see `README.md` and `LICENSE_STATUS.md`.
