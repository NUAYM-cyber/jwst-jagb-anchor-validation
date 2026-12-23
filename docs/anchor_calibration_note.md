# Anchor calibration and sensitivity cases

The canonical maser constraint is $\mu_{4258}=29.397\pm0.032$ mag, following Reid et al. (2019) as adopted in the 2026 Local Distance Network report. The GO-1685 anchor and four host catalogues are fitted jointly under one F150W luminosity-function location and per-galaxy skew-normal shapes. Host-level LF offsets are regularized hierarchically. The catalogue does not identify the two NGC 4258 subfields, so a field-specific anchor offset cannot be estimated from this release.

The individual-component maser reanalysis reports configuration-dependent distances spanning about 6.7--8.1 Mpc. Those values reflect component-selection and cadence sensitivity, not one agreed Gaussian posterior. We therefore refit at the two endpoints as separate fixed-anchor stress cases. They are not folded into the canonical $0.032$ mag Gaussian uncertainty.

The posterior covariance matrix and the component budget are in `results/posterior_covariance.csv` and `results/systematic_budget.csv`. The CCHP and SH0ES photometric systems are not combined.
