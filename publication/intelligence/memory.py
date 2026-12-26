"""Persistent research memory: one SQLite file that outlives runs.

Everything derived from a file carries that file's content hash. When the hash changes the derived row is
marked stale rather than served as current, so memory can never quietly contradict the repository.
"""
from __future__ import annotations

import datetime as dt
import json
import re
import sqlite3
import threading
from pathlib import Path

SCHEMA = """
CREATE TABLE IF NOT EXISTS files(path TEXT PRIMARY KEY, blob TEXT, tracked INT, kind TEXT, size INT, record TEXT, last_run TEXT);
CREATE TABLE IF NOT EXISTS folders(path TEXT PRIMARY KEY, digest TEXT, record TEXT, insight TEXT, insight_digest TEXT, insight_model TEXT);
CREATE TABLE IF NOT EXISTS nodes(id TEXT PRIMARY KEY, kind TEXT, label TEXT, record TEXT);
CREATE TABLE IF NOT EXISTS edges(src TEXT, rel TEXT, dst TEXT, basis TEXT, PRIMARY KEY(src, rel, dst));
CREATE TABLE IF NOT EXISTS papers(id TEXT PRIMARY KEY, record TEXT, topics TEXT, first_seen TEXT, last_seen TEXT);
CREATE TABLE IF NOT EXISTS criticisms(id TEXT PRIMARY KEY, record TEXT, state TEXT, first_run TEXT, last_run TEXT);
CREATE TABLE IF NOT EXISTS runs(id TEXT PRIMARY KEY, name TEXT, goal TEXT, phase TEXT, continues TEXT, status TEXT, at TEXT, outcome TEXT);
CREATE TABLE IF NOT EXISTS lessons(run_id TEXT, id TEXT, kind TEXT, stage TEXT, what TEXT, do_next TEXT, PRIMARY KEY(run_id, id));
CREATE TABLE IF NOT EXISTS satisfied(topic TEXT PRIMARY KEY, at TEXT, by TEXT, note TEXT);
CREATE TABLE IF NOT EXISTS dismissals(id TEXT PRIMARY KEY, at TEXT, by TEXT, why TEXT);
CREATE TABLE IF NOT EXISTS decisions(n INTEGER PRIMARY KEY AUTOINCREMENT, run_id TEXT, at TEXT, by TEXT, decision TEXT, note TEXT, framing_sha TEXT);
CREATE VIRTUAL TABLE IF NOT EXISTS text USING fts5(id UNINDEXED, kind UNINDEXED, title, body, tokenize='porter unicode61');
"""


def now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


class Memory:
    def __init__(self, path: Path):
        path.parent.mkdir(parents=True, exist_ok=True)
        self.path, self.lock = path, threading.RLock()
        self.db = sqlite3.connect(path, check_same_thread=False, timeout=30)
        self.db.row_factory = sqlite3.Row
        self.db.execute("PRAGMA journal_mode=WAL")
        self.db.executescript(SCHEMA)

    def close(self):
        self.db.close()

    def q(self, sql, *a):
        with self.lock:
            return self.db.execute(sql, a).fetchall()

    def _index(self, id_, kind, title, body):
        self.db.execute("DELETE FROM text WHERE id=?", (id_,))
        self.db.execute("INSERT INTO text VALUES(?,?,?,?)", (id_, kind, title, body))

    # ---- files and folders
    def known_blobs(self) -> dict[str, str]:
        return {r["path"]: r["blob"] for r in self.q("SELECT path, blob FROM files")}

    def save_files(self, records: list[dict], run_id: str):
        with self.lock, self.db:
            for r in records:
                self.db.execute("INSERT OR REPLACE INTO files VALUES(?,?,?,?,?,?,?)",
                                (r["path"], r["blob"], int(r["tracked"]), r["kind"], r["size"], json.dumps(r), run_id))
                body = " ".join([r.get("summary", ""), *map(str, r.get("headings", [])), *map(str, r.get("columns", [])),
                                 *map(str, r.get("functions", [])), r.get("text", "")])
                self._index("file:" + r["path"], "file", r["path"].replace("/", " ").replace("_", " "), body[:60000])

    def drop_files(self, paths: list[str]):
        with self.lock, self.db:
            for p in paths:
                self.db.execute("DELETE FROM files WHERE path=?", (p,))
                self.db.execute("DELETE FROM text WHERE id=?", ("file:" + p,))

    def files(self) -> list[dict]:
        return [json.loads(r["record"]) for r in self.q("SELECT record FROM files ORDER BY path")]

    def save_folders(self, records: list[dict]):
        with self.lock, self.db:
            self.db.execute("CREATE TEMP TABLE IF NOT EXISTS live(path TEXT PRIMARY KEY)")
            self.db.execute("DELETE FROM live")
            for r in records:
                self.db.execute("INSERT INTO live VALUES(?)", (r["path"],))
                self.db.execute("INSERT INTO folders(path,digest,record) VALUES(?,?,?) ON CONFLICT(path) DO UPDATE SET "
                                "digest=excluded.digest, record=excluded.record", (r["path"], r["digest"], json.dumps(r)))
            self.db.execute("DELETE FROM folders WHERE path NOT IN (SELECT path FROM live)")

    def folder(self, path: str) -> dict | None:
        r = self.q("SELECT * FROM folders WHERE path=?", path)
        if not r:
            return None
        d = json.loads(r[0]["record"])
        d["insight"] = json.loads(r[0]["insight"]) if r[0]["insight"] else None
        d["insight_model"] = r[0]["insight_model"]
        d["insight_stale"] = bool(r[0]["insight"]) and r[0]["insight_digest"] != r[0]["digest"]
        return d

    def folders(self) -> list[dict]:
        return [self.folder(r["path"]) for r in self.q("SELECT path FROM folders ORDER BY path")]

    def save_insight(self, path: str, digest: str, insight: dict, model: str):
        with self.lock, self.db:
            self.db.execute("UPDATE folders SET insight=?, insight_digest=?, insight_model=? WHERE path=?",
                            (json.dumps(insight), digest, model, path))
            self._index("folder:" + path, "folder", path, json.dumps(insight))

    # ---- graph
    def save_graph(self, nodes: list[dict], edges: list[dict]):
        with self.lock, self.db:
            self.db.execute("DELETE FROM nodes"); self.db.execute("DELETE FROM edges")
            self.db.execute("DELETE FROM text WHERE kind NOT IN ('file','folder','paper')")
            self.db.executemany("INSERT INTO nodes VALUES(?,?,?,?)", [(n["id"], n["kind"], n["label"], json.dumps(n)) for n in nodes])
            self.db.executemany("INSERT OR IGNORE INTO edges VALUES(?,?,?,?)", [(e["src"], e["rel"], e["dst"], e["basis"]) for e in edges])
            for n in nodes:
                if n["kind"] not in ("file", "folder"):
                    self._index(n["id"], n["kind"], n["label"], n.get("text", ""))

    def graph(self) -> tuple[list[dict], list[dict]]:
        return ([json.loads(r["record"]) for r in self.q("SELECT record FROM nodes")],
                [dict(r) for r in self.q("SELECT * FROM edges")])

    # ---- literature
    def save_papers(self, papers: dict[str, dict]):
        with self.lock, self.db:
            for pid, p in papers.items():
                old = self.db.execute("SELECT topics, first_seen FROM papers WHERE id=?", (pid,)).fetchone()
                topics = sorted(set(p["topics"]) | set(json.loads(old["topics"]) if old else []))
                self.db.execute("INSERT OR REPLACE INTO papers VALUES(?,?,?,?,?)",
                                (pid, json.dumps(p), json.dumps(topics), old["first_seen"] if old else now(), now()))
                self._index("paper:" + pid, "paper", p["title"], p["abstract"])

    # ---- criticism lifecycle: what stopped being raised is resolved, not forgotten
    def save_criticisms(self, items: list[dict], run_id: str, raisers_run: set[str]) -> dict[str, int]:
        with self.lock, self.db:
            old = {r["id"]: r for r in self.db.execute("SELECT * FROM criticisms")}
            ids = {c["id"] for c in items}
            for c in items:
                first = old[c["id"]]["first_run"] if c["id"] in old else run_id
                # A criticism the author dismissed stays dismissed; re-raising it every run is how a tool trains
                # its user to ignore it.
                state = "dismissed" if c["id"] in old and old[c["id"]]["state"] == "dismissed" else "open"
                self.db.execute("INSERT OR REPLACE INTO criticisms VALUES(?,?,?,?,?)", (c["id"], json.dumps(c), state, first, run_id))
            gone = [i for i, r in old.items() if i not in ids and r["state"] == "open"
                    and json.loads(r["record"])["raised_by"].split(":")[0] in raisers_run]
            for i in gone:
                self.db.execute("UPDATE criticisms SET state='resolved', last_run=? WHERE id=?", (run_id, i))
        return dict(open=len(items), new=len(ids - set(old)), resolved=len(gone))

    # ---- the programme: what each run was for, and what it left behind
    def record_run(self, m: dict) -> None:
        with self.lock, self.db:
            self.db.execute("INSERT OR REPLACE INTO runs VALUES(?,?,?,?,?,?,?,COALESCE((SELECT outcome FROM runs WHERE id=?),''))",
                            (m["run_id"], m.get("name", ""), m.get("goal", ""), m.get("phase", "explore"),
                             m.get("continues"), m.get("status", ""), now(), m["run_id"]))

    def record_outcome(self, run_id: str, outcome: dict) -> None:
        with self.lock, self.db:
            self.db.execute("UPDATE runs SET status=?, outcome=? WHERE id=?",
                            (outcome.get("status", ""), json.dumps(outcome), run_id))
            for l in outcome.get("lessons", []):
                self.db.execute("INSERT OR REPLACE INTO lessons VALUES(?,?,?,?,?,?)",
                                (run_id, l["id"], l["kind"], l["stage"], l["what"], l["do_next"]))

    def programme(self) -> list[dict]:
        out = []
        for r in self.q("SELECT * FROM runs ORDER BY at"):
            d = dict(r)
            d["outcome"] = json.loads(d["outcome"]) if d["outcome"] else None
            d["lessons"] = [dict(x) for x in self.q("SELECT * FROM lessons WHERE run_id=?", d["id"])]
            out.append(d)
        return out

    def satisfy(self, topic: str, by: str, note: str) -> None:
        """The author is content with this part of the work. Authors only; the engine never calls it."""
        with self.lock, self.db:
            self.db.execute("INSERT OR REPLACE INTO satisfied VALUES(?,?,?,?)", (topic, now(), by, note))

    def satisfaction(self) -> dict:
        return {r["topic"]: dict(r) for r in self.q("SELECT * FROM satisfied")}

    def dismiss(self, criticism_id: str, by: str, why: str) -> None:
        """The author has considered this criticism and will not act on it. Authors only."""
        with self.lock, self.db:
            self.db.execute("INSERT OR REPLACE INTO dismissals(id,at,by,why) VALUES(?,?,?,?)", (criticism_id, now(), by, why))
            self.db.execute("UPDATE criticisms SET state='dismissed' WHERE id=?", (criticism_id,))

    def dismissed(self) -> set[str]:
        return {r["id"] for r in self.q("SELECT id FROM dismissals")}

    # ---- author decisions
    def record_decision(self, run_id, by, decision, note, framing_sha):
        with self.lock, self.db:
            self.db.execute("INSERT INTO decisions(run_id,at,by,decision,note,framing_sha) VALUES(?,?,?,?,?,?)",
                            (run_id, now(), by, decision, note, framing_sha))

    def decisions(self) -> list[dict]:
        return [dict(r) for r in self.q("SELECT * FROM decisions ORDER BY n")]

    # ---- retrieval
    def search(self, query: str, kinds: list[str] | None = None, limit: int = 10) -> list[dict]:
        words = re.findall(r"\w+", query)
        if not words:
            return []
        match = " OR ".join(f'"{w}"' for w in words)
        sql = "SELECT id, kind, title, snippet(text,3,'[',']',' ... ',18) AS snip, bm25(text,0,0,4,1) AS score FROM text WHERE text MATCH ?"
        args: list = [match]
        if kinds:
            sql += f" AND kind IN ({','.join('?' * len(kinds))})"
            args += kinds
        return [dict(r) for r in self.q(sql + " ORDER BY score LIMIT ?", *args, limit)]

    def stats(self) -> dict:
        n = lambda t: self.q(f"SELECT COUNT(*) c FROM {t}")[0]["c"]
        return {t: n(t) for t in ("files", "folders", "nodes", "edges", "papers", "criticisms", "decisions")}
