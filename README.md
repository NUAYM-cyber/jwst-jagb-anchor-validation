# JWST JAGB Anchor Calibration, Validation, and H0 Gate

**Release:** 0.1.0 (23 December 2026). This repository does not report an H0 measurement or an H0 posterior.

> **Start here if you are new to this project.** This is repository 3 of 3 in a staged JWST JAGB series: (1) [catalogue provenance and selection audit](https://github.com/NUAYM-cyber/jwst-jagb-catalogue-provenance-audit); (2) [bounded prior sensitivity](https://github.com/NUAYM-cyber/jwst-jagb-prior-sensitivity); (3) anchor validation and H₀ gate — this repo. Each repository can be used on its own, but the Stage 11/12 scripts read two result files produced by the earlier repositories (see Reproduce). If you want to continue the research, read [`NEXT_STEPS.md`](NEXT_STEPS.md) after this README.

## Scope and result

Stages 10–12 jointly calibrate the NGC 4258 anchor and hosts, retain the 6.7 and 8.1 Mpc maser-component stress cases as separate endpoint fits, report covariance/systematic budgets, and assess validation and H0 eligibility.

- **Anchor:** canonical mu(NGC 4258) = 29.397 ± 0.032 mag. The 6.7 Mpc (mu = 29.130) and 8.1 Mpc (mu = 29.542) component cases shift host moduli by about −0.27 mag and +0.14 mag respectively (`results/anchor_sensitivity.csv`); they are kept separate and never blended into a Gaussian error.
- **Validation:** failed. Max R-hat 1.10, minimum bulk ESS 25, two divergences (`results/validation_report.json`). The 100-replicate injection test fixes the LF shape, so it is a conditional-likelihood check, not full hierarchical recovery.
- **Gate:** `NO_GO_TRACK_A` (`results/h0_gate.json`). There are no validated AST completeness grids, no host-selection function, and no matched SN Ia likelihood, so no H0 posterior is computed or exported.

## Contents

- `src/stage10_anchor_calibration.py` (anchor fits, covariance, systematic budget), `src/stage11_validation.py` (diagnostics, PPC, injection-recovery, leave-one-galaxy-out), `src/stage12_h0_gate.py` (go/no-go decision), and shared `src/model_common.py` (frozen selection, likelihood, sampler settings).
- `results/`: anchor sensitivity/diagnostics, `posterior_covariance.csv`, `systematic_budget.csv`, `posterior_predictive_checks.csv`, injection-recovery summary, `leave_one_galaxy_out.csv`, traces, `validation_report.json`, and `h0_gate.json`.
- `figures/fig7_validation_ppc.pdf`, `tables/tab4_uncertainty_budget.*`, and notes in `docs/`.
- `environment/software_versions.json`, `requirements.txt`, `logs/README.md`: recorded environment and logging guidance.
- [`NEXT_STEPS.md`](NEXT_STEPS.md): what must change (convergence, AST/selection data, honest validation, SN Ia likelihood) before any H0 step.

## Reproduce

You need the GO-1685 catalogue, which is not redistributed in this repository: download `JAGB_Stars.csv` from Zenodo record [10666761](https://zenodo.org/records/10666761) (CC BY 4.0) into `data/JAGB_Stars.csv` and record its SHA-256. The scripts verify the frozen selection counts in `src/model_common.py` and stop on mismatch. Two further inputs come from the companion repositories — copy them into `results/` first:

- `prior_mcmc_diagnostics.csv` from the [bounded prior sensitivity](https://github.com/NUAYM-cyber/jwst-jagb-prior-sensitivity) repository (Stage 11 reads it; missing-file errors name it explicitly).
- `completeness_audit.json` from the [catalogue provenance audit](https://github.com/NUAYM-cyber/jwst-jagb-catalogue-provenance-audit) repository (Stage 12 reads it).

Then, from the repository root:

```powershell
python -m pip install -r requirements.txt
python src/stage10_anchor_calibration.py
python src/stage11_validation.py
python src/stage12_h0_gate.py
```

Notes for reruns: Stage 10 reuses `results/trace_A_flat_mu.nc` if present and always refits the two endpoint cases; Stage 11 reads the canonical trace. Existing traces are supplied for audit and should not be overwritten without a logged reason. Stages 10–12 rewrite their `docs/` notes when run — check `git diff` afterwards and keep wording changes deliberate. Use chains=2, cores=1; each new trace must be saved to NetCDF immediately.

The recorded environment is in `environment/software_versions.json`; install pins in `requirements.txt` and compare data hashes before running. Use Python 3.15 where supported. For PyMC fits on a low-memory machine, use two chains and one core, save NetCDF traces immediately, and log each command and exit code. The generated sample count and diagnostics are not automatically evidence of convergence.

## Limitations and interpretation

Validation is failed: max R-hat 1.10, min bulk ESS 25, two divergences. The injection test fixes LF shape and is not full hierarchical recovery. Field LOO is impossible without field IDs; the saved galaxy-level check is descriptive, not a refit. Stage 12 is NO_GO_TRACK_A; no H0 posterior.

Do not describe this repository as resolving or reducing the Hubble tension. Do not infer H0 by converting distance shifts. See `docs/` and `data/README.md` for exact scope and provenance.

## Citation, license, and publication status

Cite this repository using [`CITATION.cff`](CITATION.cff), and cite the underlying data releases and papers independently. The repository's analysis code has no selected open-source license; see [`LICENSE_STATUS.md`](LICENSE_STATUS.md). A public GitHub repository does not itself grant permission to reuse unlicensed code. The upstream GO-1685 catalogue is CC BY 4.0 and the CCHP Zenodo v4 catalogue is CC0 1.0; preserve those source terms and attribution when reusing the data. Add a release DOI after archival if a DOI record is created.

## Related sources

- SH0ES GO-1685 public JAGB catalogue: https://zenodo.org/records/10666761
- CCHP-JAGB release: https://zenodo.org/records/15121835 and https://github.com/abiglee7/CCHP-JAGB
- Pantheon+SH0ES data release: https://github.com/PantheonPlusSH0ES/DataRelease
