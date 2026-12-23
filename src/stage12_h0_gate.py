"""Stage 12: explicit go/no-go decision for any H0 extension."""
import json
from model_common import ROOT, OUT


def main():
    audit_path = OUT / "completeness_audit.json"
    if not audit_path.exists():
        raise FileNotFoundError(
            "results/completeness_audit.json not found. Copy it from the companion "
            "jwst-jagb-catalogue-provenance-audit repository (results/ folder) into "
            "this repository's results/ folder, then rerun. See README.md / NEXT_STEPS.md."
        )
    audit = json.loads((OUT / "completeness_audit.json").read_text(encoding="utf-8"))
    passed = bool(audit.get("track_b_pass", False))
    decision = "GO" if passed else "NO_GO_TRACK_A"
    report = {"decision": decision, "h0_inference_performed": False, "track_b_completeness_gate": passed,
              "full_sn_ia_covariance_and_standardization_reproduced": False,
              "host_and_supernova_selection_corrections_verified": False,
              "reason": "Track A is active because empirical AST recovery products and the host-target selection probability are unavailable. The task has no validated matched SN Ia likelihood with full covariance and survey-selection corrections. A JAGB distance shift alone is not converted to H0.",
              "h0_posterior_exported": False}
    (OUT / "h0_gate.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    doc = """# Stage 12 decision: omit an $H_0$ inference

**Decision: NO-GO.** The manuscript reports catalogue-conditional distance-modulus sensitivity only.

Track B fails because the reviewed catalogues and MAST inventory contain no validated artificial-star recovery grids. The target list consists of named, targeted SN Ia hosts and has no empirically identified host-selection function. This analysis also does not reproduce a matched SN Ia likelihood with its full covariance, standardization, Hubble-flow sample, and survey-selection corrections.

No cosmological $H_0$ posterior is computed or exported. No point-estimate conversion from a JAGB distance shift to $H_0$ is made. The volume prior remains a bounded mathematical benchmark and is not interpreted as a correction for targeted-host selection. The machine-readable gate is `results/h0_gate.json`.
"""
    (ROOT / "docs" / "h0_gate_decision.md").write_text(doc, encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
