"""Validate the request before evaluating costs or starting any engine."""

import csv
import os
import subprocess
import sys
from pathlib import Path
from typing import Literal
from uuid import uuid4

import yaml
from pydantic import BaseModel, ConfigDict, Field

PUB = Path(__file__).resolve().parents[1]
ROOT = PUB.parent
FIXTURE = PUB / "tests/fixtures/raw_materials"
RUNS = PUB / "runs"
sys.path.insert(0, str(PUB / "scripts"))
import run_manuscript as manuscript


class Request(BaseModel):
    model_config = ConfigDict(
        extra="forbid", populate_by_name=True, allow_inf_nan=False
    )
    schema_: Literal["manuscript-request/1"] = Field(
        "manuscript-request/1", alias="schema"
    )
    request_id: str = Field(
        default_factory=lambda: uuid4().hex,
        alias="requestId",
        pattern=r"^[a-zA-Z0-9_-]{1,80}$",
    )
    research_folder: str | None = Field(None, alias="researchFolder", max_length=4096)
    profile: Literal["development", "manuscript"] = Field("development", alias="config")
    backend: Literal["stub", "gemini", "offline", "live"]
    literature: Literal["off", "cached", "online"] = "off"
    engine: Literal["run_manuscript", "intelligence"]
    journal: Literal["plos_comp_biol"] = "plos_comp_biol"
    max_usd: float | None = Field(None, alias="maxUsd", gt=0, strict=True)
    name: str = Field("", max_length=80)                 # a short, readable name for this run
    goal: str = Field("", max_length=400)                # one sentence: what this run is for
    phase: Literal["explore", "experiment", "draft"] = "explore"
    continues: str | None = Field(None, max_length=120)  # the run this one builds on
    resume_run_id: None = None
    execute: bool = Field(False, strict=True)

    def resolve(self, selected=None):
        default = str(ROOT) if self.engine == "intelligence" else ""
        folder = (
            self.research_folder
            if self.research_folder is not None
            else selected or default
        )
        return self.model_copy(update={"research_folder": folder})


def supported(folder):
    try:
        p = Path(folder)
        if p.is_absolute() and p.is_dir():
            p = p.resolve()
            if p == ROOT or (p / "idea_sparse.md").is_file():
                return p
    except (OSError, RuntimeError, ValueError):
        pass
    return None


def config(req):
    cfg = yaml.safe_load((PUB / f"config/{req.profile}.yaml").read_text())
    folder = Path(req.research_folder).resolve()
    cfg["materials_dir"] = str(folder)
    if folder != FIXTURE:
        cfg["reference_details"] = str(folder / "reference_details.json")
    return cfg


def tracked(p):
    if not p.is_relative_to(ROOT) or "Papers" in p.parts:
        return False
    rel = str(p.relative_to(ROOT))
    return bool(manuscript.git("ls-files", "--", rel)) and not manuscript.git(
        "status", "--porcelain", "--", rel
    )


def validate_materials(req, block):
    folder = supported(req.research_folder)
    if not folder or folder == ROOT:
        block(
            "missing_inputs",
            "Select a prepared materials folder with idea_sparse.md, experimental_log.md, figures and references.",
        )
        return
    cfg = config(req)
    dev = req.profile == "development"
    refs = PUB / cfg["reference_details"]
    files = [
        folder / name
        for name in (
            "idea_sparse.md",
            "experimental_log.md",
            "figures/info.json",
            "references.bib",
        )
    ] + [refs]
    if not all(p.is_file() and p.resolve() == p for p in files):
        block(
            "missing_inputs",
            "Restore the log, figures/info.json, reference_details.json and references.bib.",
        )
        return
    figures = list((folder / "figures").iterdir())
    if any(not p.is_file() or p.is_symlink() for p in figures):
        block("invalid_figures", "Use regular files in figures.")
        return
    if dev:
        # No untrusted TeX or substituted evidence reaches the development compiler.
        if (
            {p.name for p in figures}
            != {p.name for p in (FIXTURE / "figures").iterdir()}
            or any(
                p.read_bytes() != (FIXTURE / p.relative_to(folder)).read_bytes()
                for p in files[:-1] + figures
            )
            or refs.read_bytes()
            != (FIXTURE.parent / "reference_details.json").read_bytes()
        ):
            block(
                "unsupported_evidence_source",
                "Development accepts only the repository TEST MATERIALS fixture.",
            )
    else:
        import json

        from figures import FIGURES

        expected = [f for f in FIGURES if f["use"] == "main"]
        if (
            refs.read_bytes()
            != (PUB / "literature/reference_details.json").read_bytes()
            or files[3].read_bytes()
            != (PUB / "literature/verified_references.bib").read_bytes()
            or json.loads(files[2].read_text())
            != [{"name": f["name"], "caption": f["caption"]} for f in expected]
            or {p.name for p in figures}
            != {"info.json", *(f["name"] for f in expected)}
            or any(
                (folder / "figures" / f["name"]).read_bytes()
                != (ROOT / f["path"]).read_bytes()
                for f in expected
            )
        ):
            block(
                "unsupported_evidence_source",
                "Figures and references must match the verified thesis materials.",
            )
        with (PUB / "evidence/claims_evidence_matrix.csv").open() as source:
            evidence = files[1].read_text()
            for row in csv.DictReader(source):
                if (row["claim_text"] in evidence) != (
                    row["manuscript_use"] != "exclude"
                ):
                    block(
                        "evidence_mismatch",
                        "Regenerate the experimental log from the thesis claims.",
                    )
                    break
    if req.backend == "gemini" and not all(tracked(p) for p in files + figures):
        block(
            "untracked_materials",
            "Only unchanged, git-tracked thesis materials may be disclosed.",
        )
    return cfg


def preflight(req):
    req = req.resolve()
    blockers, notes = [], []
    estimate = None

    def block(code, message, owner="author"):
        blockers.append({"code": code, "message": message, "owner": owner})

    frame = req.engine == "intelligence"
    if frame != (req.backend in ("offline", "live")):
        block(
            "invalid_backend",
            "Use offline or live for Frame, stub or gemini for Write.",
        )
    if req.backend in ("live", "gemini"):
        if "request_id" not in req.model_fields_set:
            block(
                "missing_request_id", "Supply a stable request ID for this paid intent."
            )
        manuscript.load_env()
        if req.max_usd is None:
            block("missing_cap", "Supply a positive spending limit.")
        gemini = os.getenv("GEMINI_API_KEY")
        if not gemini and not (frame and os.getenv("OPENAI_API_KEY")):
            block("missing_credentials", "Configure credentials in publication/.env.")
        if os.getenv("MATERIALS_DISCLOSURE_AUTHORISED", "").lower() != "yes":
            block("disclosure_required", "Authorise disclosure outside Studio.")
        if gemini and (
            os.getenv("VERTEX_AI_PROJECT")
            or os.getenv("GEMINI_PAID_TIER_CONFIRMED", "").lower() != "yes"
        ):
            block("paid_tier_required", "Confirm paid tier and disable Vertex routing.")
    if frame:
        if supported(req.research_folder) != ROOT:
            block(
                "unsupported_evidence_source",
                "Frame requires this thesis repository root.",
            )
        if req.literature == "online":
            notes.append(
                "Search terms from config/intelligence.yaml go to Europe PMC, OpenAlex and Crossref. This is free."
            )
        if not all(
            (PUB / "intelligence" / name).is_file()
            for name in ("__main__.py", "engine.py", "contracts.py")
        ):
            block(
                "engine_unavailable",
                "Install the intelligence package and its CLI.",
                "maintainer",
            )
        notes.append(
            "Frame prepares evidence and framing only. Author decisions stay with the author."
        )
    else:
        try:
            cfg = validate_materials(req, block)
            if req.profile == "manuscript":
                with (PUB / "evidence/claims_evidence_matrix.csv").open() as matrix:
                    if any(
                        r["author_approval"] != "APPROVED"
                        and r["manuscript_use"] != "exclude"
                        for r in csv.DictReader(matrix)
                    ):
                        block(
                            "author_approval",
                            "Author approval is required for all usable claims.",
                        )
            if cfg and not blockers:
                failures, _ = manuscript.preflight(
                    cfg, req.model_copy(update={"execute": True})
                )
                for failure in failures:
                    block(
                        "runner_gate",
                        manuscript.redact(failure).replace(str(ROOT), "."),
                    )
                if not blockers:
                    calls, expected, ceiling = manuscript.estimate(
                        cfg, yaml.safe_load((PUB / "config/prices.yaml").read_text())
                    )
                    estimate = {
                        "expected_usd": expected,
                        "ceiling_usd": ceiling,
                        "calls": len(calls),
                    }
                    notes.append(
                        "Estimate excludes retries. Offline stub calls bill $0."
                    )
        except (
            OSError,
            ValueError,
            TypeError,
            KeyError,
            RuntimeError,
            subprocess.SubprocessError,
            yaml.YAMLError,
        ):
            block(
                "invalid_inputs",
                "Check inputs and run bootstrap.py --check.",
                "maintainer",
            )
    return {
        "ready": not blockers,
        "blockers": blockers,
        "notes": notes,
        "estimate": estimate,
    }
