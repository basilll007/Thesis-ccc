"""Knowledge graph linking files, scripts, artifacts, claims, experiments, figures, references and criticisms.

Every edge states its basis: `registry` (declared in the evidence layer), `code` (a path literal in a script),
`document` (a path written in a document). Only registry edges are treated as established.
"""
from __future__ import annotations

import re
from collections import defaultdict, deque

from .experiments import claims_by_experiment

CLAIM = re.compile(r"\bC\d{2}\b")
RANK = {"registry": 0, "code": 1, "document": 2}


def build(files, folders, claims, experiments, figures, refs, criticisms, topics, checks=()) -> tuple[list[dict], list[dict]]:
    N, E = {}, {}

    def node(id_, kind, label, **k):
        N.setdefault(id_, dict(id=id_, kind=kind, label=label, **k))

    def edge(s, rel, d, basis):
        if s in N and d in N and s != d:
            E.setdefault((s, rel, d), dict(src=s, rel=rel, dst=d, basis=basis))

    by_name = defaultdict(list)
    for f in files:
        node("file:" + f["path"], "file", f["path"], role=f["kind"], tracked=f["tracked"], blob=f["blob"], text=f.get("summary", ""))
        by_name[f["path"].rsplit("/", 1)[-1]].append(f["path"])
    for d in folders:
        node("folder:" + d["path"], "folder", d["path"], files=d["files"], digest=d["digest"])
    for d in folders:
        for s in d["subfolders"]:
            edge("folder:" + d["path"], "contains", "folder:" + s, "registry")

    def pinned(path):                     # 'sha:path' artifacts live in history, not in the working tree
        if ":" in path:
            node("file:" + path, "file", path, role="historical", tracked=True, blob=path.split(":")[0], text="")
        return "file:" + path

    for c in claims:
        cid = "claim:" + c["claim_id"]
        node(cid, "claim", c["claim_id"], text=c["claim_text"], use=c["manuscript_use"], status=c["verification_status"],
             approval=c["author_approval"], sample=c["sample_count"])
        node("dataset:" + c["dataset_id"], "dataset", c["dataset_id"], text="")
        edge(cid, "uses", "dataset:" + c["dataset_id"], "registry")
        a, s = pinned(c["evidence_artifact"]), pinned(c["producing_script"])
        edge(cid, "supported_by", a, "registry")
        edge(s, "produces", a, "registry")
    owned = claims_by_experiment(experiments, claims)
    for x in experiments:
        xid = "experiment:" + x["experiment_id"]
        node(xid, "experiment", x["experiment_id"], text=x["description"], status=x["status"])
        loc = x["location"].rstrip("/")
        edge(xid, "located_at", ("folder:" if "folder:" + loc in N else "file:") + loc, "registry")
        yields, ran = owned[x["experiment_id"]]
        for cid in yields:
            edge(xid, "yields", "claim:" + cid, "registry")
        for cid in ran:
            if cid not in yields:
                edge(xid, "ran_for", "claim:" + cid, "registry")
    for f in figures:
        fid = "figure:" + f["figure_id"]
        node(fid, "figure", f["figure_id"], text=f["caption"], use=f["use"])
        edge(fid, "rendered_as", "file:" + f["original_path"], "registry")
        edge("file:" + f["producing_script"], "produces", "file:" + f["original_path"], "registry")
        for p in re.split(r"[;,]\s*", f["data_source"]):
            edge(fid, "drawn_from", "file:" + p.strip(), "registry")
    for r in refs:
        node("reference:" + r["key"], "reference", r["key"], text=r["title"], doi=r["doi"], status=r["status"])
    for t in topics:
        node("topic:" + t["id"], "topic", t["id"], text=t["supports"])
        for c in t["claims"]:
            edge("topic:" + t["id"], "contextualises", "claim:" + c, "registry")
    for k in checks:
        edge("reference:" + k["key"], "about", "topic:" + k["topic"], "registry")
    for k in criticisms:
        kid = "criticism:" + k["id"]
        node(kid, "criticism", k["id"], text=k["problem"], severity=k["severity"], fix_by=k["fix_by"])
        for c in sorted(set(CLAIM.findall(" ".join([k["problem"], k["resolution"], *k["evidence"]])))):
            edge(kid, "challenges", "claim:" + c, "registry")
        for e in k["evidence"]:
            edge(kid, "cites", "file:" + re.sub(r":\d+$", "", e), "registry")

    for f in files:
        here = "file:" + f["path"]
        if f["kind"] == "script":
            for lit in f.get("paths", []):
                full = "file:" + lit
                hits = by_name.get(lit.rsplit("/", 1)[-1], [])
                if full in N:
                    edge(here, "touches", full, "code")
                elif len(hits) == 1 and hits[0].endswith(lit):
                    edge(here, "touches", "file:" + hits[0], "code")
        elif f["kind"] == "document":
            for p in set(re.findall(r"[`(]([\w./\-]+\.\w{2,6})[`)#]", f.get("text", ""))):
                edge(here, "mentions", "file:" + p, "document")
    return list(N.values()), list(E.values())


def trace(nodes, edges, start: str) -> list[dict]:
    """What a claim, figure or experiment rests on."""
    N = {n["id"]: n for n in nodes}
    out = defaultdict(list)
    for e in edges:
        if e["rel"] in ("supported_by", "uses", "located_at", "yields", "rendered_as", "drawn_from"):
            out[e["src"]].append((e["rel"], e["dst"], e["basis"]))
        elif e["rel"] == "produces":
            out[e["dst"]].append(("produced_by", e["src"], e["basis"]))
        elif e["rel"] in ("challenges", "contextualises"):
            out[e["dst"]].append((e["rel"] + "_by", e["src"], e["basis"]))
        elif e["rel"] == "about":
            out[e["dst"]].append(("covered_by", e["src"], e["basis"]))
    seen, todo, rows = {start}, deque([(start, 0)]), []
    while todo:
        cur, depth = todo.popleft()
        for rel, dst, basis in sorted(out[cur]):
            rows.append(dict(depth=depth + 1, src=cur, rel=rel, dst=dst, basis=basis, text=N[dst].get("text", "")[:160]))
            if dst not in seen:
                seen.add(dst)
                todo.append((dst, depth + 1))
    return rows


def impact(nodes, edges, path: str) -> list[dict]:
    """Which claims and figures may change if this file changes. `basis` is the weakest link on the path."""
    N = {n["id"]: n for n in nodes}
    out = defaultdict(list)
    for e in edges:
        if e["rel"] == "produces":
            out[e["src"]].append((e["dst"], e["basis"]))
        elif e["rel"] in ("supported_by", "drawn_from", "rendered_as"):
            out[e["dst"]].append((e["src"], e["basis"]))
        elif e["rel"] == "touches":
            out[e["dst"]].append((e["src"], e["basis"]))
    start = "file:" + path
    best, todo = {start: ("registry", [start])}, deque([start])
    while todo:
        cur = todo.popleft()
        basis, chain = best[cur]
        for dst, b in out[cur]:
            weak = max(basis, b, key=RANK.get)
            if dst not in best or RANK[weak] < RANK[best[dst][0]]:
                best[dst] = (weak, chain + [dst])
                todo.append(dst)
    return [dict(id=i, basis=b, via=ch, text=N[i].get("text", "")[:160]) for i, (b, ch) in sorted(best.items())
            if i.startswith(("claim:", "figure:"))]
