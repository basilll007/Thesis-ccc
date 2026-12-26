"""Offline end-to-end tests for BioPaperStudio (zero API spend).

Run: python -X utf8 -m pytest tests/test_bio_studio.py -q
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import uuid
import zipfile
from pathlib import Path

PUB = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PUB / "scripts"))

import anti_slop
import build_mind_map


def cli(script: str, *args: str, **env):
    return subprocess.run(
        [sys.executable, "-X", "utf8", str(PUB / "scripts" / script), *args],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env={**os.environ, **env},
        cwd=PUB,
    )


def test_mind_map_builds_and_isolates_excluded_claims():
    mm = build_mind_map.build_mind_map()
    assert mm["stats"]["n_workstreams"] == 5
    assert mm["stats"]["n_main_claims"] >= 13
    main_ids = {c["id"] for c in mm["claims"]["main"]}
    excl_ids = {c["id"] for c in mm["claims"]["excluded_do_not_cite"]}
    assert "C17" in excl_ids and "C18" in excl_ids
    assert "C17" not in main_ids and "C18" not in main_ids


def test_anti_slop_catches_cliches_and_unitalicized_genes():
    sloppy = (
        r"\begin{document}"
        "In recent years, our comprehensive study delves into the pivotal landscape of CXCL12 signaling. "
        "Notably, it serves as a testament to this groundbreaking paradigm shift."
        r"\end{document}"
    )
    res = anti_slop.audit_prose(sloppy)
    assert not res["passed"]
    assert res["n_cliche_hits"] >= 5
    assert "CXCL12" in res["unitalicized_genes"]

    clean = (
        r"\begin{document}"
        r"Matched non-spatial products reproduced most edge scores in pancreatic cancer. "
        r"The \textit{CXCL12}--\textit{CXCR4} axis passed false discovery rate control in 13 of 13 tumours "
        r"for the edge score, but in 0 of 13 for the proximity ratio $Q$. "
        r"Power was zero in two small sections."
        r"\end{document}"
    )
    res_clean = anti_slop.audit_prose(clean)
    assert res_clean["passed"]
    assert res_clean["n_cliche_hits"] == 0
    assert res_clean["unitalicized_genes"] == []


def test_bio_studio_end_to_end_parallel_and_overleaf_zip():
    rid = f"smoke_test/bio-pytest-{uuid.uuid4().hex[:8]}"
    rd = PUB / "runs" / rid
    try:
        r = cli("run_bio_studio.py", "--config", "development", "--backend", "stub", "--execute", "--run-id", rid, STUB_SLOP="1")
        assert r.returncode == 0, r.stdout + "\n" + r.stderr

        # Verify mind map, parallel panel reports, revision accepted & anti-slop cleaned
        assert (rd / "inputs/project_mind_map.md").exists()
        panel = json.loads((rd / "panel_round1.json").read_text(encoding="utf-8"))
        assert sorted(panel.keys()) == ["reviewer_antislop", "reviewer_biology", "reviewer_scope", "reviewer_stats"]

        qr = json.loads((rd / "quality_report.json").read_text(encoding="utf-8"))
        assert qr["worklog"][0]["accepted"] is True
        assert qr["worklog"][0]["anti_slop_after"] > qr["worklog"][0]["anti_slop_before"]
        assert qr["anti_slop"]["n_cliche_hits"] == 0
        assert qr["latex"]["manuscript"]["built"] is True
        assert qr["latex"]["manuscript_plos"]["built"] is True

        # Verify validated Overleaf ZIP archive
        zips = list(rd.glob("overleaf_manuscript_*.zip"))
        assert len(zips) == 1
        with zipfile.ZipFile(zips[0]) as zf:
            names = set(zf.namelist())
        for req in ("main.tex", "manuscript_plos.tex", "references.bib", "plos2025.bst", "compile_preview.pdf", "README_OVERLEAF.md", "quality_report.json", "mind_map.md"):
            assert req in names, f"missing {req} from Overleaf zip"
        assert any(n.startswith("figures/") for n in names)
    finally:
        shutil.rmtree(rd, ignore_errors=True)
