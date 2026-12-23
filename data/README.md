# Data provenance and setup

This repository contains no redistributed star catalogue. To rerun the scripts you need the public GO-1685 file plus two small result files from the companion repositories.

## Required inputs

1. **GO-1685 catalogue (required):** `JAGB_Stars.csv` from the SH0ES Zenodo record [10666761](https://zenodo.org/records/10666761) (CC BY 4.0). Download that exact file into `data/JAGB_Stars.csv`, record the retrieval date and SHA-256, and preserve its attribution. The Stage 10/11 scripts verify the frozen per-galaxy counts in `src/model_common.py` and stop if they differ — a mismatch means you have the wrong file/version, not that you should edit the counts.
2. **`prior_mcmc_diagnostics.csv` (required by Stage 11):** copy it from the [bounded prior sensitivity](https://github.com/NUAYM-cyber/jwst-jagb-prior-sensitivity) repository (`results/` folder) into this repository's `results/` folder.
3. **`completeness_audit.json` (required by Stage 12):** copy it from the [catalogue provenance audit](https://github.com/NUAYM-cyber/jwst-jagb-catalogue-provenance-audit) repository (`results/` folder) into this repository's `results/` folder.

## Provenance and separation

The independent CCHP GO-1995 release is Zenodo record 15121835 v4 (CC0): https://zenodo.org/records/15121835. It uses different filters/reductions and must remain separate absent an explicit, modeled transformation. This repository's fits use GO-1685 only.

Never replace either release silently with a newer version. If you intentionally upgrade a catalogue, document the new version, checksum, and licence here and expect the frozen-count checks to need a deliberate, reviewed update. No raw JWST FITS data, DOLPHOT products, or fabricated AST completeness curves are supplied.
