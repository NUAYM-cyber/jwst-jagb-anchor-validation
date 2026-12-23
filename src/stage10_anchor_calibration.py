"""Stage 10: NGC 4258 anchor calibration and discrete maser sensitivity cases."""
import json
import numpy as np
import pandas as pd
import arviz as az
from model_common import ROOT, OUT, SEED, HOSTS, GALAXIES, selected_go_samples, build_joint_model, sample_model, diagnostic_summary, posterior_array, qsummary, anchor_modulus_from_mpc


def main():
    samples, bounds = selected_go_samples()
    canonical_path = OUT / "trace_A_flat_mu.nc"
    if not canonical_path.exists():
        canonical = sample_model(build_joint_model(samples, bounds, "A_flat_mu"), canonical_path, SEED + 100)
    else:
        canonical = az.from_netcdf(canonical_path)
    rows = []
    for label, distance in [("low_component_distance_case", 6.7), ("high_component_distance_case", 8.1)]:
        mu_case = anchor_modulus_from_mpc(distance)
        path = OUT / f"trace_anchor_{label}.nc"
        idata = sample_model(build_joint_model(samples, bounds, "A_flat_mu", anchor_mu=mu_case), path, SEED + (401 if distance < 7 else 402))
        diag = diagnostic_summary(idata)
        diag.insert(0, "case", label)
        diag.to_csv(OUT / f"diagnostics_anchor_{label}.csv", index=False)
        for g in HOSTS:
            can = posterior_array(canonical, f"mu_{g}")
            alt = posterior_array(idata, f"mu_{g}")
            rows.append({"case": label, "anchor_distance_mpc": distance, "anchor_mu_mag": mu_case, "galaxy": g,
                         "mu_median": float(np.median(alt)), "mu_q16": float(np.quantile(alt, .16)), "mu_q84": float(np.quantile(alt, .84)),
                         "shift_vs_canonical_median": float(np.median(alt) - np.median(can)),
                         "max_rhat": float(diag.rhat.max()), "min_bulk_ess": float(diag.ess_bulk.min()), "divergences": int(diag.divergences_total.max()),
                         "anchor_handling": "fixed endpoint case; not combined into a Gaussian anchor error"})
    sens = pd.DataFrame(rows)
    sens.to_csv(OUT / "anchor_sensitivity.csv", index=False)
    # Posterior covariance from the canonical joint model; retain only principal calibration/distance parameters.
    names = ["M_J_location", "mu_NGC4258", "tau_LF_host", *[f"mu_{g}" for g in HOSTS], *[f"lf_offset_{g}" for g in GALAXIES]]
    flat = {n: posterior_array(canonical, n) for n in names if n in canonical.posterior}
    mat = np.column_stack([flat[n] for n in flat])
    cov = np.cov(mat, rowvar=False, ddof=1)
    cnames = list(flat)
    cov_rows = []
    for i, a in enumerate(cnames):
        for j, b in enumerate(cnames):
            cov_rows.append({"parameter_1": a, "parameter_2": b, "covariance_mag2": float(cov[i, j])})
    pd.DataFrame(cov_rows).to_csv(OUT / "posterior_covariance.csv", index=False)
    budget = [
        {"component": "NGC 4258 canonical maser anchor", "magnitude_or_status": "0.032 mag standard deviation", "treatment": "Gaussian prior on mu_NGC4258; Reid et al. 2019 as adopted by Casertano et al. 2026", "quantified_in_model": True},
        {"component": "2026 individual-maser-component reanalysis", "magnitude_or_status": "6.7 and 8.1 Mpc endpoint cases; each kept separate", "treatment": "Discrete fixed-anchor sensitivity fits; no blended Gaussian", "quantified_in_model": True},
        {"component": "LF shape and host-level location scatter", "magnitude_or_status": "posterior tau_LF_host in trace_A_flat_mu.nc", "treatment": "shared M_J location, per-galaxy skew-normal shape, hierarchical host LF offset", "quantified_in_model": True},
        {"component": "GO-1685 individual photometric errors and AST completeness", "magnitude_or_status": "not released", "treatment": "not estimated; Track A conditional analysis", "quantified_in_model": False},
        {"component": "GO-1685 field identifiers and anchor subfield offsets", "magnitude_or_status": "not released", "treatment": "not identifiable; catalogue has galaxy label only", "quantified_in_model": False},
        {"component": "CCHP-to-SH0ES filter/zeropoint transformation", "magnitude_or_status": "not modeled", "treatment": "catalogues remain separate", "quantified_in_model": False},
        {"component": "Targeted-host selection function", "magnitude_or_status": "not identified", "treatment": "fixed target list; no selection correction", "quantified_in_model": False},
    ]
    pd.DataFrame(budget).to_csv(OUT / "systematic_budget.csv", index=False)
    canonical_diag = diagnostic_summary(canonical)
    canonical_diag.insert(0, "case", "canonical_NGC4258_29.397_0.032")
    canonical_diag.to_csv(OUT / "diagnostics_anchor_canonical.csv", index=False)
    (ROOT / "docs" / "anchor_calibration_note.md").write_text("""# Anchor calibration and sensitivity cases

The canonical maser constraint is $\\mu_{4258}=29.397\\pm0.032$ mag, following Reid et al. (2019) as adopted in the 2026 Local Distance Network report. The GO-1685 anchor and four host catalogues are fitted jointly under one F150W luminosity-function location and per-galaxy skew-normal shapes. Host-level LF offsets are regularized hierarchically. The catalogue does not identify the two NGC 4258 subfields, so a field-specific anchor offset cannot be estimated from this release.

The individual-component maser reanalysis reports configuration-dependent distances spanning about 6.7--8.1 Mpc. Those values reflect component-selection and cadence sensitivity, not one agreed Gaussian posterior. We therefore refit at the two endpoints as separate fixed-anchor stress cases. They are not folded into the canonical $0.032$ mag Gaussian uncertainty.

The posterior covariance matrix and the component budget are in `results/posterior_covariance.csv` and `results/systematic_budget.csv`. The CCHP and SH0ES photometric systems are not combined.
""", encoding="utf-8")
    print(sens.to_string(index=False))
    print(f"canonical M_J median={np.median(posterior_array(canonical, 'M_J_location')):.5f}")


if __name__ == "__main__":
    main()
