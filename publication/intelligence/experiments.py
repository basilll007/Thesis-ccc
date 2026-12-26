"""Which experiments carry the paper, and which missing ones are worth running.

The score is a transparent weighted sum. It can demote an experiment but never promote one past the author's
registry: where the two disagree the more cautious role is used and the author is asked.
"""
from __future__ import annotations

import re

from .contracts import ExperimentDecision

STATUS = {"VERIFIED": 1.0, "PRELIMINARY": 0.4, "IN_PROGRESS": 0.2, "FAILED": 0.0, "NOT_REPRODUCIBLE": 0.0}
REGISTRY = {"yes": "main", "supplement": "supplement", "sensitivity only": "supplement", "no": "exclude"}
ORDER = ["exclude", "supplement", "main"]


def unit_score(u: str) -> float:
    u = u.lower()
    if re.search(r"tumour|tumor|patient|cohort", u):
        return 1.0
    if re.search(r"replicate|sections|slides", u):
        return 0.6
    return 0.5 if "not applicable" in u else 0.35


def claims_by_experiment(rows: list[dict], claims: list[dict]) -> dict[str, list[str]]:
    """Which claims each experiment yields.

    A claim belongs to the *most specific* experiment that covers it, never to a parent folder as well:
    a folder-level experiment would otherwise absorb the claims of every file-level experiment beneath it
    and be credited with results it did not produce. An experiment whose location is a script matches the
    claims that script produced.
    """
    locs = sorted({x["location"].rstrip("/") for x in rows}, key=len, reverse=True)

    def covers(loc, path):
        return bool(path) and (path == loc or path.startswith(loc + "/"))

    owner, by_script = {}, {}
    for c in claims:
        hit = next((l for l in locs if covers(l, c["evidence_artifact"])), None)
        if hit:
            owner[c["claim_id"]] = hit
        run = next((l for l in locs if covers(l, c["producing_script"])), None)
        if run:
            by_script[c["claim_id"]] = run

    def at(loc, m):
        return [c["claim_id"] for c in claims if m.get(c["claim_id"]) == loc]

    return {x["experiment_id"]: (at(x["location"].rstrip("/"), owner), at(x["location"].rstrip("/"), by_script))
            for x in rows}


def decide(rows: list[dict], claims: list[dict], files: list[dict], cfg: dict) -> list[ExperimentDecision]:
    use = {c["claim_id"]: c["manuscript_use"] for c in claims}
    owned, out = claims_by_experiment(rows, claims), []
    # `mine` scores the experiment; claims it merely ran are reported, never scored.
    for x in rows:
        loc = x["location"].rstrip("/")
        mine, ran = owned[x["experiment_id"]]
        under = [f for f in files if f["path"] == loc or f["path"].startswith(loc + "/")]
        tracked = sum(f["tracked"] for f in under) / len(under) if under else 0.0
        overlap = bool(re.search(r"under review elsewhere", x["reason"], re.I))
        comp = dict(evidence=STATUS.get(x["status"], 0.0), inference_unit=unit_score(x["unit_of_inference"]),
                    claim_support=max([{"main": 1.0, "supplement": 0.6}.get(use[c], 0.0) for c in mine], default=0.2),
                    traceability=round(tracked, 3), independence=0.3 if overlap else 1.0)
        score = round(sum(cfg["weights"][k] * v for k, v in comp.items()), 3)
        veto = []
        if x["status"] != "VERIFIED":
            veto.append(f"status is {x['status']}: {x['reason']}")
        if re.search(r"out of scope", x["reason"], re.I):
            veto.append("the author placed it out of scope")
        if mine and all(use[c] == "exclude" for c in mine):
            veto.append("its only claims are excluded: " + ", ".join(mine))
        if not under:
            veto.append(f"nothing tracked at {loc}")
        role = "exclude" if veto else "main" if score >= cfg["main_threshold"] and any(use[c] == "main" for c in mine) \
            else "supplement" if score >= cfg["supplement_threshold"] else "exclude"
        reg = REGISTRY.get(x["used_in_manuscript"], "exclude")
        # A failed pre-registered check may still be reported as a sensitivity analysis, if the author chose to.
        # Suggesting more than the registry allows is only worth raising when a claim already rests on the experiment.
        higher = ORDER.index(role) > ORDER.index(reg)
        clash = role != reg and x["used_in_manuscript"] != "sensitivity only" and (not higher or bool(mine))
        final = role if x["used_in_manuscript"] != "sensitivity only" else "supplement"
        reasons = [f"{k} {v:g}" for k, v in comp.items()]
        if overlap:
            reasons.append("overlaps a manuscript under review elsewhere; the author must declare it")
        if clash:
            reasons.append(f"engine says {role}, registry says {reg}")
        out.append(ExperimentDecision(experiment_id=x["experiment_id"], description=x["description"],
                                      role=min(final, reg, key=ORDER.index), score=score, components=comp, reasons=reasons,
                                      vetoes=veto, claim_ids=mine, script_claim_ids=ran, registry_use=x["used_in_manuscript"], needs_author_decision=clash))
    return out


STOP = set("a an and any for from in is it its more no not of on one or per that the this to was with new real verified specific".split())
words = lambda s: {w[:7] for w in re.findall(r"[a-z]{4,}", s.lower())} - STOP


def missing(md: str, criticisms: list[dict]) -> list[dict]:
    """Rank reviews/required_experiments.md by the severity of the criticism each would answer, per unit of effort."""
    sev, out = {"high": 3, "medium": 2, "low": 1}, []
    for m in re.finditer(r"(?m)^\|\s*(R\d+)\s*\|([^|]+)\|([^|]+)\|([^|]+)\|([^|]+)\|", md):
        rid, what, unlocks, effort, blocker = (g.strip() for g in m.groups())
        cost = next((v for k, v in (("hour", 1), ("day", 2), ("week", 4)) if k in effort.lower()), 8)
        blocked = not blocker.lower().startswith("none")
        w = words(what + " " + unlocks)
        hits = sorted(((len(w & words(c["problem"] + " " + c["resolution"])), sev[c["severity"]], c["id"]) for c in criticisms
                       if c["raised_by"].startswith("review:") and c["id"] != rid), reverse=True)
        top = [h for h in hits if h[0] >= 3][:2]
        value = max((h[1] for h in top), default=1)
        out.append(dict(id=rid, experiment=what, unlocks=unlocks, effort=effort, blocker=blocker, addresses=[h[2] for h in top],
                        priority=round(value / cost * (0.5 if blocked else 1), 3)))
    return sorted(out, key=lambda r: -r["priority"])


def portfolio(proposed: list[dict], criticisms: list[dict], cfg: dict) -> tuple[list[dict], str]:
    """The smallest set of missing experiments worth running now, and the reason the engine stopped there.

    Every criticism suggests another experiment, and a manuscript cannot run them all. An experiment earns a
    place only by answering a criticism no cheaper experiment already answers; the list stops at the first of
    three limits: nothing unanswered is left, the author's cap is reached, or only blocked work remains.
    """
    cap = cfg["limits"]["experiments_recommended"]
    # A missing author declaration or an unapproved claim is not answered by running anything, so counting
    # those as unanswered would make the engine look stuck on work no experiment can do.
    NOT_BY_EXPERIMENT = {"governance", "editorial", "presentation", "literature"}
    open_ids = {k["id"] for k in criticisms
                if (k["fix_by"] == "new_experiment"
                    or (k["severity"] == "high" and k["category"] not in NOT_BY_EXPERIMENT))}
    covered, chosen, blocked = set(), [], []
    stale = set(cfg.get("blocked_experiments", []))      # blocked in an earlier run; the author approved carrying that
    for r in sorted(proposed, key=lambda r: -r["priority"]):
        new = (set(r["addresses"]) & open_ids) - covered
        if r["id"] in stale and not r["blocker"].lower().startswith("none"):
            r["status"], r["why"] = "blocked", f"still blocked, as in an earlier run: {r['blocker']}"
            blocked.append(r["id"])
        elif not new:
            r["status"], r["why"] = "deferred", "answers nothing that a higher-priority experiment does not already answer"
        elif not r["blocker"].lower().startswith("none"):
            r["status"], r["why"] = "blocked", f"cannot be run yet: {r['blocker']}"
            blocked.append(r["id"])
        elif len(chosen) >= cap:
            r["status"], r["why"] = "deferred", f"beyond the {cap} experiments this manuscript plans to add"
        else:
            r["status"], r["why"] = "recommended", "answers " + ", ".join(sorted(new)) + ", which nothing else here does"
            covered |= new
            chosen.append(r)
    left = sorted(open_ids - covered)
    if not proposed:
        why = "No experiment is proposed in reviews/required_experiments.md, so there is nothing to choose between."
    elif not chosen and not left:
        why = "No experiment is recommended: no high-severity criticism is open and none asks for new data."
    elif len(chosen) >= cap:
        why = (f"Stopped at the cap of {cap} experiments. {len(left)} criticism(s) remain unanswered by experiment "
               f"and must be answered in the text instead: {', '.join(left) or 'none'}.")
    elif left:
        why = (f"Every runnable experiment that answers something new is recommended. {len(left)} criticism(s) "
               f"({', '.join(left)}) have no runnable experiment here"
               + (f"; {len(blocked)} are blocked: {', '.join(blocked)}." if blocked else "."))
    else:
        why = "Every open criticism that an experiment could answer is answered by the recommended set."
    return chosen, why
