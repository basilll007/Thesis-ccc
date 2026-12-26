"""The conversation an author holds with a paused run.

The engine stops in one place and asks one question. Everything the author wants to say there — an
instruction, a correction, a question about why something was concluded — is appended here, and the
engine reads the whole thread when it revises. Answers are deterministic and free: they come from the
run's own artifacts and from research memory, never from a model, so a paused run costs nothing to talk to.
"""
from __future__ import annotations

import datetime as dt
import json
import re
import threading
from pathlib import Path

ROLES = ("author", "engine")
KINDS = ("note", "question", "answer", "decision")
ABOUT = ("framing", "experiments", "criticisms", "references", "")
_LOCK = threading.Lock()


def stamp() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def path(run_dir: Path) -> Path:
    return run_dir / "dialogue.jsonl"


def read(run_dir: Path) -> list[dict]:
    p = path(run_dir)
    if not p.exists():
        return []
    return [json.loads(l) for l in p.read_text(encoding="utf-8").splitlines() if l.strip()]


def append(run_dir: Path, role: str, kind: str, text: str, by: str = "", about: str = "") -> dict:
    if role not in ROLES or kind not in KINDS or about not in ABOUT:
        raise ValueError(f"unknown role/kind/about: {role}/{kind}/{about}")
    if not text.strip():
        raise ValueError("an empty message says nothing")
    with _LOCK:
        msgs = read(run_dir)
        m = dict(seq=len(msgs) + 1, at=stamp(), role=role, kind=kind, by=by.strip(), text=text.strip(), about=about)
        with open(path(run_dir), "a", encoding="utf-8") as f:
            f.write(json.dumps(m, ensure_ascii=False) + "\n")
    return m


def instructions(run_dir: Path) -> str:
    """Everything the author has said, oldest first, for the next framing attempt."""
    return "\n".join(f"- {m['text']}" for m in read(run_dir) if m["role"] == "author" and m["kind"] in ("note", "decision"))


# ------------------------------------------------------------------ answering, offline and free
ID = re.compile(r"\b([CEFMR])[-]?(\d{1,2})\b")


def answer(run_dir: Path, question: str, artifacts: dict, memory=None) -> str:
    """What the run itself can say about its own output. No model, no network, no spend.

    `artifacts` maps a file name in the run directory to its parsed contents, so this stays testable
    and never reads anything the caller did not offer.
    """
    q = question.lower()
    out: list[str] = []

    for kind, n in ID.findall(question.upper()):
        forms = {f"{kind}{n}", f"{kind}{int(n)}", f"{kind}{int(n):02d}", f"{kind}-{int(n)}"}
        for src, label, key in (("criticisms.json", "criticism", "id"), ("experiments.json", "experiment", "experiment_id"),
                                ("missing_experiments.json", "proposed experiment", "id")):
            for row in artifacts.get(src, []):
                if row.get(key) in forms:
                    out.append(f"{row[key]} ({label}): " + _one_line(row))
    if ("why" in q and "stop" in q) or "stopping" in q:
        s = artifacts.get("stop_reasons.json") or {}
        out += [f"{k}: {v}" for k, v in s.items()] or ["No stop reasons were recorded for this run."]
    if "experiment" in q and not out:
        rec = [x for x in artifacts.get("experiments.json", []) if x.get("role") != "exclude"]
        out.append(f"{len(rec)} experiments are kept for the manuscript; "
                   f"{len(artifacts.get('missing_experiments.json', []))} more are proposed but not run.")
    if ("criticism" in q or "critique" in q) and not out:
        crit = artifacts.get("criticisms.json", [])
        high = [k for k in crit if k.get("severity") == "high"]
        out.append(f"{len(crit)} criticisms were recorded, {len(high)} of them high severity.")
    if memory is not None and not out:
        hits = memory.search(question)[:3]
        out += [f"{h['id']}: {' '.join(h['snip'].split())[:200]}" for h in hits]
    if not out:
        return ("I can answer from this run's own artifacts: name a claim, criticism or experiment (C08, R2, E04), "
                "ask why the engine stopped, or ask about criticisms, experiments or references. "
                "Anything else belongs in a note, which I read when you ask for a revision.")
    return "\n".join(list(dict.fromkeys(out))[:8])


def _one_line(row: dict) -> str:
    for k in ("problem", "experiment", "description"):
        if row.get(k):
            extra = f" Resolution: {row['resolution']}" if row.get("resolution") else ""
            return f"{row[k]}{extra}"
    return json.dumps(row)[:200]
