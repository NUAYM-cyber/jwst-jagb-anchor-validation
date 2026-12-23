"""Shared catalogue-conditional modeling utilities for the JWST JAGB pilot."""
from __future__ import annotations
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.stats as st
import pymc as pm
import pytensor.tensor as pt
import arviz as az

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "stage3" / "raw"
GO_FILE = ROOT / "data" / "JAGB_Stars.csv"
OUT = ROOT / "results"
LOGS = ROOT / "logs"
MU_MIN, MU_MAX = 25.0, 35.0
ANCHOR_MU, ANCHOR_SIGMA = 29.397, 0.032
SEED = 20261214
LI = {
    "NGC4258": (21.0, 24.0, 1050),
    "NGC1448": (23.0, 25.5, 816),
    "NGC1559": (23.0, 25.8, 5127),
    "NGC5584": (23.5, 26.0, 3154),
    "NGC5643": (22.5, 24.8, 1303),
}
GALAXIES = list(LI)
HOSTS = GALAXIES[1:]
PRIOR_BETA = {"A_flat_mu": 0.0, "B_flat_D": 0.2 * np.log(10.0), "C_volume_D2": 0.6 * np.log(10.0)}


def selected_go_samples() -> tuple[dict[str, np.ndarray], dict[str, tuple[float, float]]]:
    d = pd.read_csv(GO_FILE)
    if list(d.columns) != ["Galaxy", "F150W", "F277W"]:
        raise ValueError(f"Unexpected GO-1685 columns: {list(d.columns)}")
    out = {}
    bounds = {}
    color = d.F150W - d.F277W
    for g, (lo, hi, expected) in LI.items():
        sub = d.loc[(d.Galaxy == g) & (color > 1.0) & (color < 1.5) & (d.F150W > lo) & (d.F150W < hi), "F150W"]
        if len(sub) != expected:
            raise ValueError(f"Frozen selection count mismatch for {g}: {len(sub)} != {expected}")
        out[g] = sub.to_numpy(float)
        bounds[g] = (lo, hi)
    return out, bounds


def log_skew_normal_pt(x, loc, scale, shape):
    z = (x - loc) / scale
    return np.log(2.0) - 0.5 * np.log(2.0 * np.pi) - pt.log(scale) - 0.5 * z**2 + pt.log(0.5 * (1.0 + pt.erf(shape * z / np.sqrt(2.0))))


def truncated_skewnormal_loglike_pt(x, loc, scale, shape, lo: float, hi: float, n_quad: int = 48):
    """Log-likelihood conditional on a published magnitude interval, with fixed Gauss-Legendre quadrature."""
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    qx = pt.as_tensor_variable((hi + lo) / 2.0 + (hi - lo) / 2.0 * nodes)
    qw = pt.as_tensor_variable(weights * (hi - lo) / 2.0)
    log_norm = pt.logsumexp(log_skew_normal_pt(qx, loc, scale, shape) + pt.log(qw))
    return pt.sum(log_skew_normal_pt(x, loc, scale, shape)) - x.shape[0] * log_norm


def normalized_prior_logdensity_pt(mu, beta: float, lo: float = MU_MIN, hi: float = MU_MAX):
    """Log of a normalized p(mu) proportional to exp(beta*mu) on a finite interval."""
    if abs(beta) < 1e-12:
        return -np.log(hi - lo) + pt.zeros_like(mu)
    log_z = beta * lo + np.log(np.expm1(beta * (hi - lo))) - np.log(beta)
    return beta * mu - log_z


def build_joint_model(samples=None, bounds=None, prior="A_flat_mu", anchor_mu=None, anchor_sigma=ANCHOR_SIGMA):
    if samples is None or bounds is None:
        samples, bounds = selected_go_samples()
    if prior not in PRIOR_BETA:
        raise ValueError(f"Unknown distance prior {prior}")
    beta = PRIOR_BETA[prior]
    with pm.Model() as model:
        m_j = pm.Uniform("M_J_location", lower=-10.0, upper=-4.0)
        tau = pm.HalfNormal("tau_LF_host", sigma=0.15)
        if anchor_mu is None:
            mu_anchor = pm.Normal("mu_NGC4258", mu=ANCHOR_MU, sigma=anchor_sigma)
        else:
            mu_anchor = pm.Deterministic("mu_NGC4258", pt.as_tensor_variable(float(anchor_mu)))
        for gi, g in enumerate(GALAXIES):
            if g == "NGC4258":
                mu = mu_anchor
            else:
                mu = pm.Uniform(f"mu_{g}", lower=MU_MIN, upper=MU_MAX)
                if beta != 0.0:
                    pm.Potential(f"prior_{g}", normalized_prior_logdensity_pt(mu, beta))
            offset_z = pm.Normal(f"lf_offset_z_{g}", mu=0.0, sigma=1.0)
            offset = pm.Deterministic(f"lf_offset_{g}", tau * offset_z)
            sigma = pm.LogNormal(f"lf_scale_{g}", mu=np.log(0.45), sigma=0.55)
            alpha = pm.Normal(f"lf_skew_{g}", mu=0.0, sigma=4.0)
            loc = mu + m_j + offset
            lo, hi = bounds[g]
            pm.Potential(f"truncated_lf_{g}", truncated_skewnormal_loglike_pt(samples[g], loc, sigma, alpha, lo, hi))
        model.add_coord("galaxy", GALAXIES)
    return model


def sample_model(model, output: Path, seed: int, draws: int = 300, tune: int = 300):
    output.parent.mkdir(parents=True, exist_ok=True)
    with model:
        idata = pm.sample(
            draws=draws, tune=tune, chains=2, cores=1, random_seed=[seed, seed + 1],
            target_accept=0.99, progressbar=False, return_inferencedata=True,
            idata_kwargs={"log_likelihood": False},
        )
    idata.to_netcdf(output)
    return idata


def posterior_array(idata, name: str) -> np.ndarray:
    return np.asarray(idata.posterior[name]).reshape(-1)


def diagnostic_summary(idata) -> pd.DataFrame:
    variables = list(idata.posterior.data_vars)
    summ = az.summary(idata, var_names=variables, kind="diagnostics", round_to=None)
    div = int(np.asarray(idata.sample_stats.get("diverging", 0)).sum()) if "diverging" in idata.sample_stats else 0
    rows = []
    for name in variables:
        rows.append({"parameter": name, "rhat": float(summ.loc[name, "r_hat"]), "ess_bulk": float(summ.loc[name, "ess_bulk"]), "ess_tail": float(summ.loc[name, "ess_tail"]), "divergences_total": div})
    return pd.DataFrame(rows)


def qsummary(values) -> dict:
    x = np.asarray(values, float)
    return {"median": float(np.median(x)), "q16": float(np.quantile(x, .16)), "q84": float(np.quantile(x, .84)), "q025": float(np.quantile(x, .025)), "q975": float(np.quantile(x, .975))}


def anchor_modulus_from_mpc(distance_mpc: float) -> float:
    return float(5.0 * np.log10(distance_mpc) + 25.0)
