"""Append-only events.jsonl for live monitoring. Summaries are templates filled with counts and names:
model text, prompts, file contents and raw exceptions never go in."""
from __future__ import annotations

import contextlib
import datetime as dt
import hashlib
import json
import threading
from pathlib import Path

from . import contracts as c


def stamp() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="milliseconds").replace("+00:00", "Z")


class EventLog:
    def __init__(self, run_dir: Path, run_id: str):
        self.dir, self.run_id, self.path = run_dir, run_id, run_dir / "events.jsonl"
        self.lock, self.seq = threading.Lock(), 0
        if self.path.exists():
            raw = self.path.read_bytes()
            if raw and not raw.endswith(b"\n"):          # a killed process can leave half a line
                raw = raw[:raw.rfind(b"\n") + 1]
                self.path.write_bytes(raw)
            self.seq = raw.count(b"\n")
        self._stop, self._beat = threading.Event(), None

    def emit(self, type: str, **k) -> dict:
        with self.lock:
            self.seq += 1
            e = c.Event(event_id=f"{self.run_id}:{self.seq}", seq=self.seq, run_id=self.run_id, ts=stamp(), type=type, **k)
            d = e.model_dump(by_alias=True)
            with open(self.path, "a", encoding="utf-8") as f:
                f.write(json.dumps(d, ensure_ascii=False) + "\n")
        return d

    @contextlib.contextmanager
    def agent(self, stage: str, id: str, name: str, doing: str, round: int | None = None):
        """Wrap one unit of work. The body sets done['summary'], and optionally done['artifacts'] or done['usage']."""
        who, t0, done = dict(id=id, name=name), stamp(), {}
        self.emit("agent.started", stage=stage, agent=who, summary=doing, started_at=t0, round=round)
        try:
            yield done
        except BaseException as e:
            self.emit("agent.failed", stage=stage, agent=who, status="failed", started_at=t0, round=round,
                      summary_code=type(e).__name__, summary=f"{name} stopped ({type(e).__name__}).")
            raise
        self.emit("agent.finished", stage=stage, agent=who, status="done", started_at=t0, round=round, **done)

    def artifact(self, stage: str, label: str, path: Path) -> dict:
        rel = str(path.relative_to(self.dir))
        a = dict(id=hashlib.sha256(rel.encode()).hexdigest()[:10], label=label, kind=path.suffix.lstrip("."),
                 sha256=hashlib.sha256(path.read_bytes()).hexdigest(), path=rel)
        self.emit("artifact.ready", stage=stage, status="done", summary=f"{label} ready.", artifacts=[a])
        return a

    def start_heartbeat(self, every: float = 10.0):
        def beat():
            while not self._stop.wait(every):
                self.emit("heartbeat")
        self._beat = threading.Thread(target=beat, daemon=True)
        self._beat.start()

    def close(self):
        """Stop the heartbeat and wait for it, so that a terminal event really is the last line."""
        self._stop.set()
        if self._beat:
            self._beat.join()
