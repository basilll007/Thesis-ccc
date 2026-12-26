"""Public projections. Never expose raw run logs, exceptions, or private state."""

import csv
import hashlib
import json

from . import store
from .intake import RUNS

try:
    from intelligence.contracts import to_frontend_frame
except ModuleNotFoundError as exc:
    if exc.name not in ("intelligence", "intelligence.contracts"):
        raise

    # The standalone manuscript checkout predates intelligence/1.
    def to_frontend_frame(e):
        usage = e.get("usage")
        return {
            "id": f"evt_{e['seq']:06d}",
            "timestamp": e["ts"],
            "runId": e["run_id"],
            "wave": e.get("round"),
            "stage": e["stage"],
            "agent": (e.get("agent") or {}).get("name", ""),
            "section": e["section"],
            "elapsedMs": None,
            "summary": e["summary"],
            "tool": None,
            "status": {
                "working": "running",
                "retrying": "running",
                "done": "completed",
                "waiting": "waiting_approval",
                "blocked": "waiting_approval",
            }.get(e["status"], e["status"]),
            "artifactPath": e["artifacts"][0]["path"] if e.get("artifacts") else None,
            "blocker": e.get("blocker"),
            "usage": {
                "inputTokens": usage["input"],
                "outputTokens": usage["output"],
                "usd": usage["counted_usd"],
            }
            if usage
            else None,
        }


def discover():
    for manifest in RUNS.glob("*/*/run_manifest.json"):
        folder = manifest.parent
        if (
            folder.resolve() != folder
            or manifest.is_symlink()
            or not store.VALID.fullmatch(folder.name)
            or not store.VALID.fullmatch(folder.parent.name)
        ):
            continue
        try:
            data = json.loads(manifest.read_text())
            if not isinstance(data, dict):
                continue
            engine = (
                "intelligence"
                if folder.parent.name == "intelligence"
                else "run_manuscript"
            )
            req = {
                "engine": engine,
                "backend": data.get("options", data).get("backend"),
                "max_usd": data.get("options", data).get("max_usd"),
                "profile": (data.get("config") or {}).get("mode"),
            }
            status = {
                "complete": "completed",
                "completed": "completed",
                "waiting": "waiting_approval",
                "waiting_approval": "waiting_approval",
                "proposing": "waiting_approval",      # waiting at the carry-forward gate, not the framing one
                "failed": "failed",
            }.get(data.get("status"))
            with store.db() as c:
                c.execute(
                    """INSERT OR IGNORE INTO runs VALUES(?,NULL,?,?,?,?,?,NULL)""",
                    (
                        folder.name,
                        json.dumps(req),
                        str(folder.relative_to(RUNS)),
                        status or "interrupted",
                        data.get("started") or "",
                        data.get("finished") or "",
                    ),
                )
        except (ValueError, OSError, AttributeError, TypeError):
            continue


def usage(row):
    backend = json.loads(row["request"])["backend"]
    public = {
        "stage",
        "model",
        "est_input",
        "input",
        "output",
        "usd",
        "ok",
        "seconds",
        "at",
    }
    entries = [
        {k: v for k, v in item.items() if k in public}
        for item in store.lines(store.directory(row), "usage.jsonl")
    ]
    return {
        "entries": entries,
        "totalUsd": sum(r.get("usd", 0) for r in entries),
        "inputTokens": sum(r.get("input", 0) for r in entries),
        "outputTokens": sum(r.get("output", 0) for r in entries),
        "billed": False if backend in ("stub", "offline") else None,
    }


def artifacts(root):
    for p in root.rglob("*"):
        name = p.relative_to(root).as_posix()
        if p.suffix.lower() not in {
            ".tex",
            ".pdf",
            ".png",
            ".bib",
            ".csv",
            ".md",
            ".json",
            ".zip",
        } or p.name in {"run_manifest.json", "stages.json"}:
            continue
        try:
            store.safe_file(root, name)
            yield name
        except (ValueError, RuntimeError, OSError):
            continue


def records(root, name):
    try:
        with store.safe_file(root, name).open() as f:
            return list(csv.DictReader(f))
    except OSError:
        return []


def gate(root):
    """Which gate a run is holding at, so the UI never offers the wrong decision."""
    try:
        status = json.loads((root / "run_manifest.json").read_text(encoding="utf-8")).get("status")
    except (OSError, ValueError):
        return None
    return {"proposing": "carry_forward", "waiting": "framing"}.get(status)


def programme_of(root):
    """A run's place in the chain: what it is for, and what it builds on."""
    try:
        m = json.loads((root / "run_manifest.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return {k: m.get(k) for k in ("name", "goal", "phase", "continues")} if m.get("goal") or m.get("continues") else None


def framing(root):
    """Is there a framing, and did an author accept exactly this one? A hash mismatch is never shown as accepted."""

    def load(name):
        try:
            return store.safe_file(root, name).read_bytes()
        except OSError:
            return None

    body = load("framing.json")
    if body is None:
        return {"state": "none"}
    out = {
        "state": "proposed",
        "artifact": "framing.json",
        "dossier": "dossier.md" if load("dossier.md") else None,
    }
    try:
        manifest = json.loads(load("run_manifest.json") or b"{}")
        decision = json.loads(load("decision.json") or b"{}")
        if not decision:
            return out
        same = decision.get("framing_sha") == hashlib.sha256(body).hexdigest()
        if manifest.get("status") != "complete" or decision.get("decision") != "accept" or not same:
            return dict(out, state="invalid", reason="The recorded decision does not match this framing.")
    except (ValueError, AttributeError):
        return dict(out, state="invalid", reason="The recorded decision cannot be read.")
    return dict(
        out,
        state="accepted",
        by=decision.get("by"),
        at=decision.get("at"),
        writerInput="idea_sparse.proposed.md" if load("idea_sparse.proposed.md") else None,
        nextSteps=[
            "Copy idea_sparse.proposed.md to publication/raw_materials/idea_sparse.md yourself.",
            "Restore the other files in publication/raw_materials/.",
            "Run scripts/collect_evidence.py, then scripts/validate_evidence.py.",
            "Approve each claim with scripts/validate_evidence.py --approve. Accepting a framing does not approve claims.",
        ],
    )


def snapshot(rid, summary=False):
    row = store.get(rid)
    root = store.directory(row)
    req = json.loads(row["request"])
    store.sync(rid)
    history = store.events(rid)
    files = sorted(artifacts(root))
    counts = usage(row)
    result = {
        "runId": rid,
        "run_id": rid,
        "engine": req["engine"],
        "backend": req["backend"],
        "status": row["status"],
        "createdAt": row["created"],
        "updatedAt": row["updated"],
        "configMode": req["profile"],
        "max_usd": req["max_usd"],
        "spendCapUsd": req["max_usd"],
        "path": "publication/runs/" + row["folder"],
        "usage": counts["entries"],
        "totalUsd": counts["totalUsd"],
        "events": history,
        "last_seq": len(history),
        "artifactCount": len(files),
        "hasPdf": "manuscript/manuscript.pdf" in files,
        "hasTex": "manuscript/manuscript.tex" in files,
        "hasOverleafZip": any(f.endswith(".zip") for f in files),
    }
    if (
        req["engine"] == "intelligence"
        and history
        and row["status"] not in store.ACTIVE
    ):
        state = {
            "run.waiting": "waiting_approval",
            "run.finished": "completed",
            "run.stopped": "stopped",
            "run.failed": "failed",
        }.get(history[-1]["type"])
        if state and row["status"] in ("waiting_approval", "interrupted"):
            result["status"] = state
    if req["engine"] == "intelligence":
        result["framing"] = framing(root)
        result["gate"] = gate(root)
        result["programme"] = programme_of(root)
    if summary:
        result["events"] = [to_frontend_frame(e) for e in history]
        return result
    citations = records(root, "reference_registry.csv")
    if "citation_checks.json" in files:
        citations = json.loads(
            store.safe_file(root, "citation_checks.json").read_text()
        )
    if not citations and "inputs/reference_details.json" in files:
        refs = json.loads(
            store.safe_file(root, "inputs/reference_details.json").read_text()
        )
        citations = list(refs.values())
    return dict(
        result,
        artifacts=files,
        citations=citations,
        claims=records(root, "claims_evidence_matrix.csv"),
    )


def ids():
    store.reconcile()
    discover()
    with store.db() as c:
        return [r[0] for r in c.execute("SELECT id FROM runs ORDER BY created DESC")]
