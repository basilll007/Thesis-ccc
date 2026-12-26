"""Recursive, incremental analysis of the thesis repository.

Git supplies the content hash of every unmodified tracked file, so a repeat scan reads only what changed.
Folders are summarised bottom-up: a folder's digest covers everything beneath it.
"""
from __future__ import annotations

import ast
import csv
import gzip
import hashlib
import io
import json
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path, PurePosixPath

TEXT = {".md": "document", ".txt": "document", ".html": "page", ".py": "script", ".yaml": "config", ".yml": "config",
        ".json": "data", ".csv": "table", ".log": "log"}
KIND = {**TEXT, ".gz": "table", ".npz": "array", ".npy": "array", ".png": "image", ".jpg": "image", ".svg": "image",
        ".tif": "image", ".pdf": "image", ".bib": "references"}
PATHLIKE = re.compile(r"^[\w.\-/ ]+\.(?:csv|json|gz|npz|npy|h5ad|md|png|pdf|parquet|yaml|yml)$")
PVALUE = re.compile(r"(?:^|_)(?:p|pval|p_value|pvalue|q|qval|fdr|q_bh|p_adj)(?:$|_)", re.I)


def git(repo: Path, *a: str) -> str:
    return subprocess.run(["git", "-C", str(repo), *a], capture_output=True, check=True).stdout.decode("utf-8", "replace")


def listing(repo: Path, never: list[str], skip: list[str]) -> list[dict]:
    """Every file git knows or would add, with a content hash. Ignored files (data, secrets) never appear."""
    out = {}
    for line in filter(None, git(repo, "ls-files", "-s", "-z").split("\0")):
        meta, path = line.split("\t", 1)
        out[path] = dict(path=path, blob=meta.split()[1], tracked=True)
    changed = set(filter(None, git(repo, "diff", "HEAD", "--name-only", "-z").split("\0")))
    new = set(filter(None, git(repo, "ls-files", "-o", "--exclude-standard", "-z").split("\0")))
    for path in changed | new:
        p = repo / path
        if p.is_file():
            out[path] = dict(path=path, blob="wt:" + hashlib.sha256(p.read_bytes()).hexdigest()[:32], tracked=False)
        else:
            out.pop(path, None)
    blocked = lambda p: any(p.startswith(x) or f"/{x}" in p or PurePosixPath(p).name == x for x in never + skip)
    rows = [r for p, r in sorted(out.items()) if not blocked(p) and (repo / p).is_file()]
    for r in rows:
        r["size"] = (repo / r["path"]).stat().st_size
        r["kind"] = KIND.get(PurePosixPath(r["path"]).suffix.lower(), "other")
    return rows


def _table(raw: bytes, whole: bool) -> dict:
    text = raw.decode("utf-8-sig", "replace")
    rows = csv.reader(io.StringIO(text))
    try:
        cols = next(rows)
    except (StopIteration, csv.Error):
        return dict(columns=[], rows=0)
    n = None
    if whole and b'"' not in raw:            # no quoting, so every line is a row; far cheaper than parsing
        n = sum(1 for x in raw.splitlines() if x.strip()) - 1
    elif whole:
        try:
            n = sum(1 for _ in rows)
        except csv.Error:
            n = None
    return dict(columns=cols[:80], rows=n, tests=[c for c in cols if PVALUE.search(c)][:20])


def _script(text: str) -> dict:
    try:
        tree = ast.parse(text)
    except SyntaxError as e:
        return dict(summary=f"does not parse: line {e.lineno}", functions=[], paths=[])
    names = [n.name for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.ClassDef))]
    lits = {n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str) and PATHLIKE.match(n.value)}
    seeds = sorted({ast.unparse(n.value) for n in ast.walk(tree) if isinstance(n, ast.Assign)
                    for t in n.targets if isinstance(t, ast.Name) and "seed" in t.id.lower() and isinstance(n.value, ast.Constant)})
    doc = (ast.get_docstring(tree) or "").strip()
    return dict(summary=" ".join(doc.split())[:400], functions=names[:60], paths=sorted(lits)[:80], seeds=seeds)


def analyse(repo: Path, row: dict, max_bytes: int) -> dict:
    p, kind = repo / row["path"], row["kind"]
    rec = dict(row, summary="")
    if kind not in ("table", "data", "document", "page", "script", "config", "log"):
        return rec
    big = row["size"] > max_bytes
    try:
        if p.suffix == ".gz":
            with gzip.open(p, "rb") as f:
                raw = f.read(max_bytes + 1)
            big = len(raw) > max_bytes
        else:
            with open(p, "rb") as f:
                raw = f.read(max_bytes)
    except (OSError, EOFError) as e:
        return dict(rec, summary=f"unreadable: {type(e).__name__}")
    if kind == "table":
        if p.suffix == ".gz" and not p.name.endswith(".csv.gz"):
            return rec
        return dict(rec, **_table(raw, not big))
    text = raw.decode("utf-8", "replace")
    if kind == "script":
        rec.update(_script(text))
    elif kind == "document":
        heads = [m[1].strip() for m in re.finditer(r"(?m)^#{1,3}\s+(.+)$", text)]
        prose = [" ".join(b.split()) for b in re.split(r"\n\s*\n", text) if b.strip() and not b.lstrip().startswith(("#", "|", "```", "<!--"))]
        rec.update(headings=heads[:40], summary=(prose[0] if prose else "")[:500], text=text[:40000])
    elif kind == "page":
        body = re.sub(r"(?s)<(script|style).*?</\1>", " ", text)
        title = re.search(r"(?s)<title>(.*?)</title>", text)
        rec.update(headings=[re.sub(r"<[^>]+>", "", h).strip()[:120] for h in re.findall(r"(?s)<h[1-3][^>]*>(.*?)</h[1-3]>", body)][:40],
                   summary=(title[1].strip() if title else "")[:300], text=" ".join(re.sub(r"<[^>]+>", " ", body).split())[:40000])
    elif kind == "data" and not big:
        try:
            d = json.loads(text)
            rec["summary"] = f"object: {', '.join(list(d)[:25])}" if isinstance(d, dict) else f"{type(d).__name__} of {len(d) if hasattr(d, '__len__') else 1}"
        except ValueError:
            rec["summary"] = "invalid JSON"
    elif kind == "log":
        errs = len(re.findall(r"(?m)Traceback|^\s*\w*Error:", text))
        rec["summary"] = f"{text.count(chr(10))} lines" + (f", {errs} error lines" if errs else "")
    return rec


def folders(files: list[dict]) -> list[dict]:
    """Bottom-up roll-up of every directory, including the root ('.')."""
    own: dict[str, list[dict]] = defaultdict(list)
    names = {"."}
    for f in files:
        parent = str(PurePosixPath(f["path"]).parent)
        own[parent].append(f)
        names |= {str(x) for x in PurePosixPath(f["path"]).parents}
    children = defaultdict(list)
    for n in names - {"."}:
        children[str(PurePosixPath(n).parent)].append(n)
    done: dict[str, dict] = {}

    def roll(d: str) -> dict:
        kids = [roll(c) for c in sorted(children[d])]
        kinds = Counter(f["kind"] for f in own[d])
        for k in kids:
            kinds.update(k["kinds"])
        digest = hashlib.sha256("".join([f["path"] + f["blob"] for f in own[d]] + [k["digest"] for k in kids]).encode()).hexdigest()[:24]
        docs = [f["path"] for f in own[d] if f["kind"] == "document"] + [x for k in kids for x in k["documents"]]
        tests = sum(len(f.get("tests", [])) > 0 for f in own[d]) + sum(k["tables_with_tests"] for k in kids)
        done[d] = dict(path=d, digest=digest, files=len(own[d]) + sum(k["files"] for k in kids), kinds=dict(kinds),
                       subfolders=[k["path"] for k in kids], documents=docs[:40], tables_with_tests=tests,
                       untracked=sum(not f["tracked"] for f in own[d]) + sum(k["untracked"] for k in kids),
                       size=sum(f["size"] for f in own[d]) + sum(k["size"] for k in kids))
        return done[d]

    roll(".")
    return [done[k] for k in sorted(done)]
