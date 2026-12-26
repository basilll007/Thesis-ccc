"""Build a unified, evidence-grounded Project Mind Map for the entire Thesis-ccc project.

Reads  : FINDINGS.md, README.md, docs/*_SUMMARY*.md, model_dev/reports/*.md,
         evidence/{claims_evidence_matrix.csv,figure_manifest.csv,reference_registry.csv},
         literature/verified_references.bib, reviews/*.md, config/journals/plos_comp_biol.yaml,
         raw_materials/{idea_sparse,dataset_description,methods_details,limitations}.md (if present).
Writes : evidence/project_mind_map.json
         evidence/project_mind_map.md
         evidence/project_mind_map.mmd  (Mermaid diagram)

Enforces strict exclusion hygiene: claims with manuscript_use == 'exclude' are isolated
under `excluded_do_not_cite` so drafting agents never pull withdrawn or out-of-scope results.
Never modifies anything outside publication/.
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import re
from pathlib import Path

import yaml
from common import PUB, REPO, git

EV = PUB / "evidence"
RAW = PUB / "raw_materials"


def _read_text(path: Path, limit: int = 8000) -> str:
    if not path.exists():
        return ""
    text = path.read_text(encoding="utf-8", errors="replace").strip()
    return text if len(text) <= limit else text[:limit].rstrip() + "\n...[truncated]..."


def _extract_headings(md: str) -> list[str]:
    return [m.group(2).strip() for m in re.finditer(r"^(#{1,3})\s+(.+)$", md, re.M)][:12]


def _extract_bullets(md: str, limit: int = 8) -> list[str]:
    out = []
    for line in md.splitlines():
        s = line.strip()
        if s.startswith(("- ", "* ")) and len(s) > 12:
            out.append(s[2:].strip())
        if len(out) >= limit:
            break
    return out


def _read_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def build_mind_map(journal_id: str = "plos_comp_biol") -> dict:
    journal_path = PUB / "config" / "journals" / f"{journal_id}.yaml"
    journal = yaml.safe_load(journal_path.read_text(encoding="utf-8")) if journal_path.exists() else {}

    claims = _read_csv(EV / "claims_evidence_matrix.csv")
    figures = _read_csv(EV / "figure_manifest.csv")
    refs = _read_csv(EV / "reference_registry.csv")

    main_claims = [c for c in claims if c["manuscript_use"] == "main"]
    supp_claims = [c for c in claims if c["manuscript_use"] == "supplement"]
    excl_claims = [c for c in claims if c["manuscript_use"] == "exclude"]
    main_figs = [f for f in figures if f.get("use") == "main"]
    verified_refs = [r for r in refs if r.get("status") == "VERIFIED"]

    # Map thesis workstreams directly from repo docs (read-only)
    workstream_specs = [
        ("breast_xenium_diagnostic", "Breast Xenium Diagnostic (2-FOV)", "docs/PROJECT_CONTEXT.md", "10x Xenium V1 Human Breast (7,163 cells, 280 genes, 6-NN)"),
        ("pdac_v2_audit", "PDAC CosMx v2 Tumour-Level Audit", "docs/PDAC_SUMMARY_v2.md", "Mendeley kx6b69n3cb v1 (13 tumours, 16 sections)"),
        ("pdac_v3_nulls_calibration", "PDAC v3 Constrained Nulls & Calibration", "docs/PDAC_SUMMARY_v3.md", "Mendeley PDAC-SMI + semi-synthetic planted effects"),
        ("chain_v1", "Chain Extension (A→B→C Relay Test)", "docs/CHAIN_SUMMARY_v1.md", "Mendeley PDAC-SMI (44 chain×program tests)"),
        ("model_dev_v1", "Model Development (Spillover & Neighbours)", "model_dev/reports/MODEL_REPORT_v1.md", "Mendeley PDAC-SMI (tumour-grouped CV)"),
    ]
    workstreams = []
    for wid, title, rel_path, dataset in workstream_specs:
        p = REPO / rel_path
        text = _read_text(p, limit=4000)
        ws_claims = []
        for c in main_claims + supp_claims:
            ds = (c.get("dataset_id", "") + " " + c.get("evidence_artifact", "")).lower()
            if (wid == "breast_xenium_diagnostic" and "breast" in ds) or \
               (wid == "pdac_v2_audit" and "phased" in ds) or \
               (wid == "pdac_v3_nulls_calibration" and "v3_phase" in ds) or \
               (wid == "chain_v1" and "chain" in ds) or \
               (wid == "model_dev_v1" and "model_dev" in ds):
                ws_claims.append(c["claim_id"])
        workstreams.append({
            "id": wid,
            "title": title,
            "source_doc": rel_path,
            "dataset": dataset,
            "present": p.exists(),
            "key_headings": _extract_headings(text),
            "claim_ids": sorted(set(ws_claims)),
        })

    # Harvest key critiques & open gaps (read-only)
    review_dir = PUB / "reviews"
    review_highlights = {}
    if review_dir.exists():
        for rp in sorted(review_dir.glob("*.md")):
            review_highlights[rp.stem] = _extract_bullets(_read_text(rp, limit=3000), limit=5)

    findings_md = _read_text(REPO / "FINDINGS.md", limit=5000)
    limitations_md = _read_text(RAW / "limitations.md", limit=5000) if (RAW / "limitations.md").exists() else ""
    idea_md = _read_text(RAW / "idea_sparse.md", limit=5000) if (RAW / "idea_sparse.md").exists() else ""

    # Narrative arc tailored specifically to PLOS Computational Biology
    narrative_arc = [
        {"stage": "1. Problem", "focus": "Spatial L–R proximity scores conflate cell-type abundance, score form, tissue zonation, and segmentation spillover with signaling.", "claims": ["C01", "C02"]},
        {"stage": "2. Exact Diagnostic (Breast Xenium)", "focus": "Matched dyadic decomposition (M_exact, E, Q) strips score-form bias; regional zonation (12–60 µm) and count-only decoys explain apparent hits.", "claims": ["C03", "C04", "C05", "C06", "C07"]},
        {"stage": "3. Tumour-Level Cohort Test (PDAC CosMx)", "focus": "Edge and non-spatial scores are 13/13 BH-significant; proximity-specific Q is 0/13 at tumour level (weak shared positive shift: 10/13, Wilcoxon p=0.016).", "claims": ["C08", "C09", "C10"]},
        {"stage": "4. Calibration & Alternative Explanations", "focus": "Semi-synthetic calibration exposes zero power at low T-cell counts and 200 µm zonation false positives; macrophages carry 23% fibroblast marker spillover and same-type neighbours drive prediction.", "claims": ["C11", "C12", "C13"]},
        {"stage": "5. Supplementary Underpowered Relay Check", "focus": "No A→B→C relay met rule (0/44), power ≤ 0.04 — absence of support is not evidence of absence.", "claims": ["C14"]},
    ]

    mind_map = {
        "schema_version": "1.0",
        "generated_at": dt.datetime.now().isoformat(timespec="seconds"),
        "repo_commit": git("rev-parse", "HEAD"),
        "project_title": "Matched Non-Spatial Dyadic Auditing of Spatial Cell–Cell Communication Inference",
        "target_journal": {
            "id": journal.get("id", journal_id),
            "name": journal.get("name", "PLOS Computational Biology"),
            "article_type": journal.get("article_type", "Research Article"),
            "scope_fit": journal.get("scope", {}).get("fit_for_this_project", "").strip(),
            "out_of_scope_traps": journal.get("scope", {}).get("out_of_scope_traps", []),
        },
        "core_research_goal": (
            "Determine how much of the inferred spatial cell–cell communication (CCC) signal in "
            "single-cell-resolution spatial transcriptomics (breast Xenium and PDAC CosMx) survives "
            "matched non-spatial dyadic baselines (M_exact, E, Q), spatially constrained block-permutation "
            "nulls, semi-synthetic power/false-positive calibration, segmentation spillover checks, and "
            "same-type neighbour prediction controls — with the tumour/patient as the unit of inference."
        ),
        "cross_workstream_themes": _extract_bullets(findings_md, limit=6),
        "narrative_arc": narrative_arc,
        "workstreams": workstreams,
        "claims": {
            "main": [
                {
                    "id": c["claim_id"],
                    "type": c["claim_type"],
                    "text": c["claim_text"],
                    "dataset": c["dataset_id"],
                    "sample": c["sample_count"],
                    "test": c["statistical_test"],
                    "uncertainty": c["uncertainty"],
                    "approval": c["author_approval"],
                    "artifact": c["evidence_artifact"],
                }
                for c in main_claims
            ],
            "supplement": [
                {
                    "id": c["claim_id"],
                    "type": c["claim_type"],
                    "text": c["claim_text"],
                    "sample": c["sample_count"],
                    "uncertainty": c["uncertainty"],
                }
                for c in supp_claims
            ],
            "excluded_do_not_cite": [
                {
                    "id": c["claim_id"],
                    "status": c["verification_status"],
                    "reason": c["claim_text"][:160],
                }
                for c in excl_claims
            ],
        },
        "figures": [
            {"id": f["figure_id"], "path": f["original_path"], "caption": f["caption"], "status": f["verification_status"]}
            for f in main_figs
        ],
        "verified_references": [
            {"key": r["key"], "status": r["status"], "doi": r.get("doi", "")}
            for r in verified_refs
        ],
        "limitations_source": limitations_md,
        "review_highlights": review_highlights,
        "idea_snapshot_present": bool(idea_md),
        "stats": {
            "n_workstreams": len(workstreams),
            "n_main_claims": len(main_claims),
            "n_supp_claims": len(supp_claims),
            "n_excluded_claims": len(excl_claims),
            "n_main_figures": len(main_figs),
            "n_verified_refs": len(verified_refs),
        },
    }
    return mind_map


def render_markdown(mm: dict) -> str:
    lines = [
        "# Project Mind Map — Spatial CCC Inference Audit",
        "",
        f"- **Generated:** {mm['generated_at']} at commit `{mm['repo_commit'][:12]}`",
        f"- **Target Journal:** {mm['target_journal']['name']} ({mm['target_journal']['article_type']})",
        f"- **Scope Fit:** {mm['target_journal']['scope_fit']}",
        "",
        "## Core Research Goal",
        mm["core_research_goal"],
        "",
        "## Narrative Arc (Manuscript Backbone)",
    ]
    for step in mm["narrative_arc"]:
        lines.append(f"- **{step['stage']}** (`{', '.join(step['claims'])}`): {step['focus']}")

    lines += ["", "## Workstreams Mapped"]
    for ws in mm["workstreams"]:
        status = "OK" if ws["present"] else "MISSING"
        cids = ", ".join(ws["claim_ids"]) or "none"
        lines.append(f"- **{ws['title']}** [{status}] — *{ws['dataset']}* (claims: {cids})")

    lines += ["", f"## Eligible Main Claims ({mm['stats']['n_main_claims']})"]
    for c in mm["claims"]["main"]:
        lines.append(f"- **{c['id']}** ({c['type']}, approval={c['approval']}): {c['text']} *(n={c['sample']}; {c['uncertainty']})*")

    if mm["claims"]["supplement"]:
        lines += ["", f"## Supplementary Claims ({mm['stats']['n_supp_claims']})"]
        for c in mm["claims"]["supplement"]:
            lines.append(f"- **{c['id']}**: {c['text']} *({c['uncertainty']})*")

    lines += ["", f"## DO NOT CITE / EXCLUDED ({mm['stats']['n_excluded_claims']})"]
    for c in mm["claims"]["excluded_do_not_cite"]:
        lines.append(f"- **{c['id']}** [{c['status']}]: {c['reason']}")

    lines += ["", f"## Manuscript Figures ({mm['stats']['n_main_figures']})"]
    for f in mm["figures"]:
        lines.append(f"- **{f['id']}** (`{f['path']}`): {f['caption']}")

    if mm["review_highlights"]:
        lines += ["", "## Internal Critique Guardrails"]
        for stem, bullets in mm["review_highlights"].items():
            if bullets:
                lines.append(f"- **{stem}**: " + " | ".join(bullets[:2]))

    lines += ["", "## Out-of-Scope Traps"]
    for trap in mm["target_journal"]["out_of_scope_traps"]:
        lines.append(f"- {trap}")

    return "\n".join(lines).strip() + "\n"


def render_mermaid(mm: dict) -> str:
    lines = [
        "flowchart TD",
        '  G["Core Goal: Audit Spatial CCC Inference\\n(Tumour = Unit of Inference)"]',
        '  G --> B["Breast Xenium 2-FOV\\n(7,163 cells, 280 genes)"]',
        '  G --> P["PDAC CosMx Cohort\\n(13 tumours, 16 sections)"]',
        '  G --> S["Calibration & Confound Controls"]',
        '  B --> C02["Exact Dyadic Identity\\nM_exact, E, Q (C01-C02)"]',
        '  C02 --> C03["Matched vs Additive\\nZonation 12-60um (C03-C05)"]',
        '  C03 --> C06["Count-Only Decoys &\\nResponse Ledger (C06-C07)"]',
        '  P --> C08["CXCL12-CXCR4 CAF->T:\\nEdge 13/13 vs Q 0/13 (C08-C10)"]',
        '  S --> C11["Planted Effects & 200um\\nZonation FP (C11)"]',
        '  S --> C12["23% Spillover & Same-Type\\nNeighbours (C12-C13)"]',
        '  P --> C14["3-Cell Relays: 0/44\\nPower <= 0.04 (C14, Supp)"]',
        '  C06 --> M["PLOS Computational Biology\\nManuscript + Overleaf ZIP"]',
        '  C08 --> M',
        '  C11 --> M',
        '  C12 --> M',
        '  C14 --> M',
    ]
    return "\n".join(lines) + "\n"


def write_mind_map(journal_id: str = "plos_comp_biol") -> dict:
    EV.mkdir(parents=True, exist_ok=True)
    mm = build_mind_map(journal_id=journal_id)
    (EV / "project_mind_map.json").write_text(json.dumps(mm, indent=2, ensure_ascii=False), encoding="utf-8")
    (EV / "project_mind_map.md").write_text(render_markdown(mm), encoding="utf-8")
    (EV / "project_mind_map.mmd").write_text(render_mermaid(mm), encoding="utf-8")
    return mm


def main() -> None:
    mm = write_mind_map()
    s = mm["stats"]
    print(
        f"Mind map built: {s['n_workstreams']} workstreams, {s['n_main_claims']} main claims, "
        f"{s['n_supp_claims']} supp, {s['n_excluded_claims']} excluded (isolated), "
        f"{s['n_main_figures']} figures, {s['n_verified_refs']} verified refs."
    )
    print(f"Saved: {EV / 'project_mind_map.json'}, .md, .mmd")


if __name__ == "__main__":
    main()
