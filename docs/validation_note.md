# Stage 11 validation scope

ArviZ diagnostics are computed for every prior fit and both discrete anchor stress cases. The working acceptance threshold used here is $\hat R<1.01$, bulk ESS at least 400, and zero divergences; the ESS cutoff is an operational diagnostic criterion, not a preregistered threshold. The outcome and per-parameter values are in `results/all_mcmc_diagnostics.csv` and `results/validation_report.json`.

Posterior predictive checks compare the observed and replicated catalogue medians, standard deviations, and skewness under the truncated skew-normal likelihood. A 100-replicate synthetic test injects known distances into truncated catalogues with known, fixed LF shape. It tests the conditional likelihood and the bounded prior calculation. It does not validate a completeness function, because no AST data are available.

The GO-1685 catalogue has no field identifiers, so leave-one-field-out analysis cannot be performed. The reported leave-one-galaxy-out rows are descriptive contrasts and are not hierarchical refits.
