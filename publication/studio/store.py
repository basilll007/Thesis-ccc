"""SQLite index and single execution lease shared by CLI and HTTP processes."""

import datetime as dt
import fcntl
import json
import os
import re
import sqlite3
import subprocess
import sys
from contextlib import contextmanager
from pathlib import Path
from uuid import uuid4

from .intake import PUB, RUNS, preflight

DB = Path(os.environ.get("STUDIO_DB", RUNS / "studio.sqlite3")).absolute()
ACTIVE = ("queued", "running", "paused")
FINAL = {0: "completed", 2: "blocked", 3: "waiting_approval"}
VALID = re.compile(r"[A-Za-z0-9_-]{1,120}")


class Conflict(Exception):
    pass


def now():
    return (
        dt.datetime.now(dt.UTC)
        .isoformat(timespec="milliseconds")
        .replace("+00:00", "Z")
    )


@contextmanager
def db():
    DB.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(DB, timeout=10)
    con.row_factory = sqlite3.Row
    try:
        with con:
            yield con
    finally:
        con.close()


def lease():
    handle = DB.with_suffix(".lock").open("a")
    try:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        handle.close()
        return None
    return handle


def init():
    with db() as c:
        c.executescript("""
        CREATE TABLE IF NOT EXISTS runs (
          id TEXT PRIMARY KEY, request_id TEXT UNIQUE, request TEXT, folder TEXT UNIQUE,
          status TEXT, created TEXT, updated TEXT, action TEXT);
        CREATE TABLE IF NOT EXISTS events (
          run TEXT, seq INTEGER, payload TEXT, PRIMARY KEY(run,seq));
        CREATE TABLE IF NOT EXISTS settings (key TEXT PRIMARY KEY, value TEXT);
        """)
    reconcile()


def directory(row):
    path = RUNS / row["folder"]
    if path.resolve() != path or not path.is_relative_to(RUNS):
        raise FileNotFoundError
    return path


def get(rid):
    with db() as c:
        row = c.execute("SELECT * FROM runs WHERE id=?", (rid,)).fetchone()
    if row is None:
        raise FileNotFoundError
    return row


def safe_file(root, name):
    p = root / name
    if (
        not name
        or Path(name).is_absolute()
        or any(part.startswith(".") for part in name.split("/"))
        or p.resolve() != p
        or not p.is_relative_to(root)
        or not p.is_file()
        or p.stat().st_nlink != 1
    ):
        raise FileNotFoundError
    return p


def lines(root, name):
    try:
        with safe_file(root, name).open("rb") as stream:
            for line in stream:
                if line.endswith(b"\n"):
                    obj = json.loads(line)
                    if isinstance(obj, dict):
                        yield obj
    except (OSError, ValueError, RuntimeError):
        return


def event(rid, seq, kind, status, summary, **fields):
    return dict(
        schema="studio-event/1",
        seq=seq,
        event_id=f"{rid}:{seq}",
        run_id=rid,
        ts=now(),
        type=kind,
        status=status,
        summary=summary,
        **{
            "agent": None,
            "stage": "",
            "section": "",
            "started_at": None,
            "attempt": 1,
            "round": None,
            "summary_code": kind,
            "artifacts": [],
            "blocker": None,
            "usage": None,
            **fields,
        },
    )


def sync(rid):
    root = directory(get(rid))
    with db() as c:
        seq = c.execute(
            "SELECT coalesce(max(seq),0) FROM events WHERE run=?", (rid,)
        ).fetchone()[0]
        for item in lines(root, "events.jsonl"):
            if item.get("seq", 0) <= seq:
                continue
            if item.get("seq") != seq + 1 or item.get("run_id") != rid:
                break
            seq += 1
            c.execute(
                "INSERT OR IGNORE INTO events VALUES(?,?,?)",
                (rid, seq, json.dumps(item)),
            )


def events(rid, after=0):
    with db() as c:
        return [
            json.loads(r[0])
            for r in c.execute(
                "SELECT payload FROM events WHERE run=? AND seq>? ORDER BY seq",
                (rid, after),
            )
        ]


def finish(rid, status):
    try:
        sync(rid)
    except OSError:
        status = "failed"
    with db() as c:
        c.execute(
            "UPDATE runs SET status=?, updated=?, action=NULL WHERE id=?",
            (status, now(), rid),
        )
        last = c.execute(
            "SELECT seq,payload FROM events WHERE run=? ORDER BY seq DESC LIMIT 1",
            (rid,),
        ).fetchone()
        kind = {
            "completed": "run.finished",
            "waiting_approval": "run.waiting",
            "cancelled": "run.stopped",
            "stopped": "run.stopped",
        }.get(status, "run.failed")
        if not last or json.loads(last[1])["type"] != kind:
            seq = last[0] + 1 if last else 1
            state = {
                "completed": "done",
                "waiting_approval": "waiting",
                "blocked": "blocked",
            }.get(status, "failed")
            obj = event(rid, seq, kind, state, "Run " + status.replace("_", " ") + ".")
            c.execute("INSERT INTO events VALUES(?,?,?)", (rid, seq, json.dumps(obj)))


def reconcile():
    lock = lease()
    if not lock:
        return
    with lock:
        with db() as c:
            rows = c.execute(
                "SELECT * FROM runs WHERE status IN (?,?,?)", ACTIVE
            ).fetchall()
        for row in rows:
            finish(row["id"], "interrupted")


def submit(req):
    payload = req.model_dump_json(exclude={"execute"})
    with db() as c:
        existing = c.execute(
            "SELECT * FROM runs WHERE request_id=?", (req.request_id,)
        ).fetchone()
    if existing:
        if existing["request"] != payload:
            raise Conflict("Request ID already used for different inputs.")
        return {"run_id": existing["id"], "runId": existing["id"]}
    check = preflight(req)
    if not check["ready"]:
        return check
    lock = lease()
    if not lock:
        with db() as c:
            same = c.execute(
                "SELECT id FROM runs WHERE request=?", (payload,)
            ).fetchone()
        if same:
            return {"run_id": same[0], "runId": same[0]}
        raise Conflict("Another run is active.")
    with lock:
        with db() as c:
            existing = c.execute(
                "SELECT * FROM runs WHERE request_id=?", (req.request_id,)
            ).fetchone()
        if existing:
            if existing["request"] != payload:
                raise Conflict("Request ID already used for different inputs.")
            return {"run_id": existing["id"], "runId": existing["id"]}
        rid = "run_" + uuid4().hex
        if req.engine == "intelligence" and (req.name or req.goal):
            from intelligence.programme import next_id          # readable, ordered ids: 004-null-model
            rid = next_id(RUNS / "intelligence", req.name, req.goal)
            with db() as c:
                if c.execute("SELECT 1 FROM runs WHERE id=?", (rid,)).fetchone():
                    raise Conflict("A run with that number already exists.")
        group = (
            "intelligence"
            if req.engine == "intelligence"
            else ("smoke_test" if req.profile == "development" else "v001")
        )
        if (RUNS / group).resolve() != RUNS / group:
            raise Conflict("Invalid run workspace.")
        with db() as c:
            c.execute(
                "INSERT INTO runs VALUES(?,?,?,?,?,?,?,NULL)",
                (
                    rid,
                    req.request_id,
                    payload,
                    f"{group}/{rid}",
                    "queued",
                    now(),
                    now(),
                ),
            )
        try:
            child = subprocess.Popen(
                [sys.executable, "-m", "studio.worker", rid, str(lock.fileno())],
                cwd=PUB,
                pass_fds=(lock.fileno(),),
                start_new_session=True,
                stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            import threading

            threading.Thread(target=child.wait, daemon=True).start()
        except OSError:
            finish(rid, "failed")
            raise
    return {"run_id": rid, "runId": rid}


def control(rid, action):
    with db() as c:
        allowed = {"pause": ("running",), "resume": ("paused",), "cancel": ACTIVE}[
            action
        ]
        row = get(rid)
        if row["status"] not in allowed or row["action"]:
            raise Conflict(
                "Action unavailable. Author decisions require the engine's author workflow."
            )
        changed = c.execute(
            "UPDATE runs SET action=? WHERE id=? AND status=? AND action IS NULL",
            (action, rid, row["status"]),
        ).rowcount
        if not changed:
            raise Conflict("Run state changed.")
    return {"runId": rid, "action": action, "accepted": True}
