"""Stage 11: MCMC diagnostics, catalogue-conditional PPC, and injection-recovery."""
import json
import numpy as np
import pandas as pd
import scipy.stats as st
import arviz as az
from model_common import ROOT, OUT, SEED, HOSTS, GALAXIES, PRIOR_BETA, MU_MIN, MU_MAX, ANCHOR_MU, ANCHOR_SIGMA, selected_go_samples, posterior_array, diagnostic_summary


def truncated_draw(rng, n, loc, scale, shape, lo, hi):
    chunks = []
    got = 0
    while got < n:
        batch = st.skewnorm.rvs(shape, loc=loc, scale=scale, size=max(64, int((n-got)*1.25)), random_state=rng)
        batch = batch[(batch > lo) & (batch < hi)]
        chunks.append(batch)
        got += len(batch)
    return np.concatenate(chunks)[:n]


def log_likelihood_grid(x, mu_grid, m_j, offset, scale, shape, lo, hi):
    locs = mu_grid + m_j + offset
    logpdf = st.skewnorm.logpdf(x[None, :], shape, loc=locs[:, None], scale=scale)
    log_norm = np.log(np.maximum(
        st.skewnorm.cdf(hi, shape, loc=locs, scale=scale)
        - st.skewnorm.cdf(lo, shape, loc=locs, scale=scale), 1e-300
    ))
    return logpdf.sum(axis=1) - len(x) * log_norm


def normalized_prior_logpdf_grid(mu_grid, prior_beta):
    if abs(prior_beta) < 1e-12:
        return np.full(len(mu_grid), -np.log(MU_MAX - MU_MIN))
    log_z = np.log(np.expm1(prior_beta * (MU_MAX - MU_MIN))) + prior_beta * MU_MIN - np.log(prior_beta)
    return prior_beta * mu_grid - log_z


def normalized_weights(logw):
    w = np.exp(logw - np.max(logw))
    return w/w.sum()


def main():
    samples, bounds = selected_go_samples()
    trace_path = OUT / "trace_A_flat_mu.nc"
    idata = az.from_netcdf(trace_path)
    diag = diagnostic_summary(idata)
    prior_diag_path = OUT / "prior_mcmc_diagnostics.csv"
    if not prior_diag_path.exists():
        raise FileNotFoundError(
            "results/prior_mcmc_diagnostics.csv not found. Copy it from the companion "
            "jwst-jagb-prior-sensitivity repository (results/ folder) into this "
            "repository's results/ folder, then rerun. See README.md / NEXT_STEPS.md."
        )
    prior_diags = pd.read_csv(OUT / "prior_mcmc_diagnostics.csv")
    anchor_diags = []
    for p in OUT.glob("diagnostics_anchor_*.csv"):
        anchor_diags.append(pd.read_csv(p))
    all_diag = pd.concat([prior_diags, *anchor_diags], ignore_index=True) if anchor_diags else prior_diags
    all_diag.to_csv(OUT / "all_mcmc_diagnostics.csv", index=False)
    max_rhat = float(all_diag.rhat.max())
    min_ess_bulk = float(all_diag.ess_bulk.min())
    total_div = int(all_diag.divergences_total.max())
    # Posterior predictive draws from the truncated skew-normal data model.
    rng = np.random.default_rng(SEED + 711)
    ppc_rows = []
    for g in GALAXIES:
        loc = posterior_array(idata, f"mu_{g}" if g != "NGC4258" else "mu_NGC4258") + posterior_array(idata, "M_J_location") + posterior_array(idata, f"lf_offset_{g}")
        scale = posterior_array(idata, f"lf_scale_{g}")
        shape = posterior_array(idata, f"lf_skew_{g}")
        x = samples[g]
        rep_stats = []
        nd = min(250, len(loc))
        inds = rng.integers(0, len(loc), size=nd)
        lo, hi = bounds[g]
        for j in inds:
            rep = truncated_draw(rng, len(x), loc[j], scale[j], shape[j], lo, hi)
            rep_stats.append((np.median(rep), np.std(rep, ddof=1), st.skew(rep, bias=False)))
        rep_stats = np.asarray(rep_stats)
        obs = np.array([np.median(x), np.std(x, ddof=1), st.skew(x, bias=False)])
        labels = ["median_mag", "std_mag", "skew"]
        for k, label in enumerate(labels):
            ppc_rows.append({"galaxy": g, "statistic": label, "observed": float(obs[k]), "rep_median": float(np.median(rep_stats[:, k])),
                             "rep_q025": float(np.quantile(rep_stats[:, k], .025)), "rep_q975": float(np.quantile(rep_stats[:, k], .975)),
                             "posterior_predictive_tail_probability": float(np.mean(rep_stats[:, k] >= obs[k]))})
    pd.DataFrame(ppc_rows).to_csv(OUT / "posterior_predictive_checks.csv", index=False)
    # 100 injected truncated catalogues. LF shape is known in this calibration experiment.
    truths = {"NGC4258": 29.397, "NGC1448": 31.30, "NGC1559": 31.50, "NGC5584": 31.79, "NGC5643": 30.56}
    m_j_true, scale_true, shape_true = -6.85, 0.48, 1.2
    grid_n = 301
    mock_rows = []
    for sim in range(100):
        anchor_observed = truths["NGC4258"] + rng.normal(0, ANCHOR_SIGMA)
        xa = truncated_draw(rng, len(samples["NGC4258"]), truths["NGC4258"]+m_j_true, scale_true, shape_true, *bounds["NGC4258"])
        mu_grid_a = np.linspace(truths["NGC4258"]-.25, truths["NGC4258"]+.25, grid_n)
        ll_a = log_likelihood_grid(xa, mu_grid_a, m_j_true, 0., scale_true, shape_true, *bounds["NGC4258"])
        wa = normalized_weights(ll_a + st.norm.logpdf(mu_grid_a, loc=anchor_observed, scale=ANCHOR_SIGMA))
        for g in HOSTS:
            xh = truncated_draw(rng, len(samples[g]), truths[g]+m_j_true, scale_true, shape_true, *bounds[g])
            mu_grid_h = np.linspace(truths[g]-.25, truths[g]+.25, grid_n)
            ll_h = log_likelihood_grid(xh, mu_grid_h, m_j_true, 0., scale_true, shape_true, *bounds[g])
            for prior, beta in PRIOR_BETA.items():
                wh = normalized_weights(ll_h + normalized_prior_logpdf_grid(mu_grid_h, beta))
                ia = rng.choice(grid_n, size=4000, p=wa)
                ih = rng.choice(grid_n, size=4000, p=wh)
                delta = mu_grid_h[ih] - mu_grid_a[ia]
                q16, q84 = np.quantile(delta, [.16,.84])
                q025, q975 = np.quantile(delta, [.025,.975])
                truth = truths[g]-truths["NGC4258"]
                mock_rows.append({"simulation": sim, "galaxy": g, "prior": prior, "true_delta_mu": truth,
                                  "posterior_median_delta_mu": float(np.median(delta)), "bias": float(np.median(delta)-truth),
                                  "covered_68": bool(q16 <= truth <= q84), "covered_95": bool(q025 <= truth <= q975),
                                  "known_lf_shape": "truncated skew-normal; fixed scale=0.48, skew=1.2"})
    mock = pd.DataFrame(mock_rows)
    mock.to_csv(OUT / "synthetic_injection_recovery.csv", index=False)
    cov = mock.groupby(["galaxy", "prior"]).agg(
        bias_mag=("bias", "mean"),
        rmse_mag=("bias", lambda x: float(np.sqrt(np.mean(np.asarray(x) ** 2)))),
        coverage68=("covered_68", "mean"),
        coverage95=("covered_95", "mean"),
        simulations=("simulation", "nunique"),
    ).reset_index()
    cov.to_csv(OUT / "synthetic_injection_recovery_summary.csv", index=False)
    # Leave-one-galaxy-out stability is descriptive only; there are no GO-1685 field IDs.
    loo_rows = []
    for excluded in HOSTS:
        remaining = [g for g in HOSTS if g != excluded]
        for estimator in ["mean", "median"]:
            estimator_fn = getattr(np, estimator)
            anchor_est = estimator_fn(samples["NGC4258"])
            host_contrasts = [estimator_fn(samples[g]) - anchor_est for g in remaining]
            loo_rows.append({"excluded_host": excluded, "estimator": estimator, "remaining_host_count": len(remaining), "mean_remaining_host_contrast_mag": float(np.mean(host_contrasts)), "interpretation": "descriptive leave-one-galaxy-out; not a refitted hierarchical posterior"})
    pd.DataFrame(loo_rows).to_csv(OUT / "leave_one_galaxy_out.csv", index=False)
    report = {"mcmc": {"max_rhat": max_rhat, "required_rhat_lt_1_01": max_rhat < 1.01, "min_bulk_ess": min_ess_bulk, "working_bulk_ess_threshold_400_met": min_ess_bulk >= 400, "max_divergences_in_any_fit": total_div, "zero_divergences": total_div == 0, "chains": 2, "cores": 1, "sampler": "PyMC NUTS; ArviZ diagnostics"},
              "posterior_predictive_checks": "truncated skew-normal catalogue-conditional checks for median, standard deviation, and skewness", "synthetic_injection_recovery": {"replicates": 100, "shape_known_fixed": True, "counts_match_selected_catalogue": True, "selection_conditioned_on_published_magnitude_intervals": True, "full_hierarchical_recovery": False, "note": "calibration experiment fixes LF shape and tests the truncated likelihood and bounded distance priors; it does not validate missing AST or host-selection functions"},
              "leave_one_out": {"field_level": "not possible: GO-1685 release has no field identifier", "galaxy_level": "descriptive sample-contrast check only; no separate refit"},
              "validation_pass": bool(max_rhat < 1.01 and min_ess_bulk >= 400 and total_div == 0)}
    (OUT / "validation_report.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    (ROOT / "docs" / "validation_note.md").write_text("""# Stage 11 validation scope

ArviZ diagnostics are computed for every prior fit and both discrete anchor stress cases. The working acceptance threshold used here is $\\hat R<1.01$, bulk ESS at least 400, and zero divergences; the ESS cutoff is an operational diagnostic criterion, not a preregistered threshold. The outcome and per-parameter values are in `results/all_mcmc_diagnostics.csv` and `results/validation_report.json`.

Posterior predictive checks compare the observed and replicated catalogue medians, standard deviations, and skewness under the truncated skew-normal likelihood. A 100-replicate synthetic test injects known distances into truncated catalogues with known, fixed LF shape. It tests the conditional likelihood and the bounded prior calculation. It does not validate a completeness function, because no AST data are available.

The GO-1685 catalogue has no field identifiers, so leave-one-field-out analysis cannot be performed. The reported leave-one-galaxy-out rows are descriptive contrasts and are not hierarchical refits.
""", encoding="utf-8")
    print(json.dumps(report, indent=2))
    print(cov.to_string(index=False))


if __name__ == "__main__":
    main()
