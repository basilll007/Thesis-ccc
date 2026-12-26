"""Runs as a programme: each one has a goal, inherits from the last, and leaves something behind.

A single run is not the unit of work. A manuscript is reached over several, and the engine is only useful
if run four knows what runs one to three found out. This module holds that memory between them: how a run
is named, what it may inherit, what it recorded when it ended, and how the next one acts on it.

Nothing here decides anything on the author's behalf. An inheritance is a *proposal* until a person approves
it, and the phase only moves forward when a person says the science is ready.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

PHASES = ("explore", "experiment", "draft")
LESSON_KINDS = ("model_failure", "blocked_experiment", "thin_topic", "gate_rejection", "author_revision")


# ------------------------------------------------------------------ identity
def slug(text: str, limit: int = 48) -> str:
    s = re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-")
    return s[:limit].rstrip("-") or "run"


def next_id(runs_dir: Path, name: str, goal: str) -> str:
    """`NNN-slug`: ordered, readable, and unique without a clock or a hash."""
    used = []
    if runs_dir.exists():
        used = [int(m[1]) for d in runs_dir.iterdir() if (m := re.match(r"^(\d{3})-", d.name))]
    return f"{max(used, default=0) + 1:03d}-{slug(name or goal)}"


# ------------------------------------------------------------------ what a new run may inherit
def proposal(parent: dict, parent_dir: Path, goal: str) -> dict:
    """What the next run would carry over from its parent, for the author to approve or trim.

    Only settled things are proposed: a decision the author made, a criticism they dismissed, an
    instruction they typed, and a lesson the parent recorded. Findings are never carried: the next run
    re-derives those from the repository, so a stale conclusion cannot survive a change to the data.
    """
    out = []
    d = parent_dir / "decision.json"
    if d.exists():
        rec = json.loads(d.read_text(encoding="utf-8"))
        out.append(dict(kind="decision", id=parent["run_id"], apply=True,
                        summary=f"{rec.get('decision', 'decision')} by {rec.get('by', 'unknown')}"
                                + (f": {rec['note']}" if rec.get("note") else "")))
    talk = parent_dir / "dialogue.jsonl"
    if talk.exists():
        for m in (json.loads(l) for l in talk.read_text(encoding="utf-8").splitlines() if l.strip()):
            if m["role"] == "author" and m["kind"] in ("note", "decision") and m["text"].strip():
                out.append(dict(kind="instruction", id=f"{parent['run_id']}#{m['seq']}", apply=True,
                                summary=m["text"][:160]))
    o = parent_dir / "outcome.json"
    if o.exists():
        for l in json.loads(o.read_text(encoding="utf-8")).get("lessons", []):
            out.append(dict(kind="lesson", id=l["id"], apply=True, summary=f"{l['what']} Next: {l['do_next']}"))
    return dict(**{"from": parent["run_id"]}, goal=goal, proposes=out)


def inherited(carry: dict) -> dict:
    """The approved proposal, grouped by kind, as the engine consumes it."""
    out = {k: [] for k in ("decision", "instruction", "lesson", "dismissal")}
    for p in carry.get("proposes", []):
        if p.get("apply"):
            out.setdefault(p["kind"], []).append(p)
    return out


# ------------------------------------------------------------------ what a run leaves behind
def lessons(manifest: dict, run_dir: Path) -> list[dict]:
    """What this run learned, in a form the next one can act on. Derived from what actually happened."""
    out, seen = [], set()

    def add(kind, stage, what, do_next):
        key = (kind, stage, what)
        if key in seen:
            return
        seen.add(key)
        out.append(dict(id=f"L{len(out) + 1}", kind=kind, stage=stage, what=what, do_next=do_next))

    for n in manifest.get("notes", []):
        m = re.match(r"(.+?) did not complete \((.+?)\)", n) or re.match(r"(.+?) failed \((.+?)\)", n)
        if m:
            add("model_failure", m[1], f"The {m[1]} step did not complete ({m[2]}).",
                "Start that role on the other provider, or run it offline and keep the deterministic result.")
        if "rejected" in n and "framing" in n:
            add("gate_rejection", "framing", n, "Give the proposal the faults it broke as explicit constraints.")
    err = manifest.get("error")
    if err:
        add("model_failure", manifest.get("failed_stage", "run"), f"The run stopped: {err}.",
            "Fix the cause, then continue the chain; the scan and the literature cache are reused.")

    prop = run_dir / "missing_experiments.json"
    if prop.exists():
        for r in json.loads(prop.read_text(encoding="utf-8")):
            if r.get("status") == "blocked":
                add("blocked_experiment", "experiments", f"{r['id']} could not be run: {r['blocker']}",
                    f"Do not recommend {r['id']} again until that blocker changes.")
    cov = run_dir / "literature_coverage.json"
    if cov.exists():
        for t in json.loads(cov.read_text(encoding="utf-8")).get("gaps", []):
            add("thin_topic", "literature", f"Too few relevant papers on {t}.",
                f"Search {t} again with different wording, or add a reference to the library by hand.")
    talk = run_dir / "dialogue.jsonl"
    if talk.exists():
        for m in (json.loads(l) for l in talk.read_text(encoding="utf-8").splitlines() if l.strip()):
            if m["role"] == "author" and m["kind"] == "decision" and "revis" in m["text"].lower():
                add("author_revision", "framing", f"The author asked for a revision: {m['text'][:120]}",
                    "Carry that instruction into the next framing before the first draft.")
    return out


def outcome(manifest: dict, run_dir: Path) -> dict:
    """Did this run do what it set out to do? Judged against its own stated goal, not against a score."""
    status = manifest.get("status", "unknown")
    reached = status in ("complete", "waiting")
    what = {
        "complete": "The framing was accepted and written for the manuscript writers.",
        "waiting": "The evidence, criticism and framing are ready; it is waiting for the author's decision.",
        "blocked": "Nothing was produced: " + "; ".join(manifest.get("blockers", [])) or "the run was blocked.",
        "failed": f"The run stopped before finishing: {manifest.get('error', 'unknown error')}.",
        "stopped": "The run was cancelled.",
    }.get(status, f"The run ended as {status}.")
    return dict(goal=manifest.get("goal", ""), phase=manifest.get("phase", "explore"), status=status,
                reached=reached, what=what, lessons=lessons(manifest, run_dir))


# ------------------------------------------------------------------ acting on what was learned
def apply_lessons(items: list[dict], cfg: dict, roles: dict | None) -> tuple[dict, dict | None, list[str]]:
    """Turn inherited lessons into this run's settings. Returns (cfg, roles, notes) and never silently.

    Deterministic and small on purpose: a lesson changes one setting, and the change is written in the
    notes where the author can see it. Learning that cannot be explained is not learning.
    """
    cfg, notes = json.loads(json.dumps(cfg)), []
    roles = dict(roles) if roles else None
    failures = {}
    for l in items:
        kind, text = l.get("kind"), l.get("summary", "")
        if kind == "model_failure":
            for role in ("analyst", "framer", "critic"):
                if role in text.lower():
                    failures[role] = failures.get(role, 0) + 1
        elif kind == "thin_topic":
            cfg["limits"]["literature_rounds"] = min(cfg["limits"]["literature_rounds"] + 1, 6)
            notes.append("one more literature round, because a topic was thin last run")
        elif kind == "blocked_experiment":
            cfg.setdefault("blocked_experiments", [])
            if (rid := re.search(r"\b(R\d+)\b", text)) and rid[1] not in cfg["blocked_experiments"]:
                cfg["blocked_experiments"].append(rid[1])
                notes.append(f"{rid[1]} stays out of the recommended set until its blocker changes")
    if roles:
        other = {"openai": "gemini", "gemini": "openai"}
        for role, n in failures.items():
            if n >= 2 and role in roles:
                from .llm import provider
                prov = provider(roles[role])
                fallback = cfg["models"]["fallback"].get(other[prov])
                if fallback:
                    roles[role] = fallback
                    notes.append(f"{role} starts on {fallback}: it failed twice on the other provider")
    return cfg, roles, sorted(set(notes))
