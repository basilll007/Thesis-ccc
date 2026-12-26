"""Detached supervisor. Never retry a paid job after a crash."""

import os
import signal
import subprocess
import sys
import time

from . import store
from .intake import PUB, Request, preflight


def command(req, rid):
    if req.engine == "run_manuscript":
        return [sys.executable, "-X", "utf8", "-m", "studio.writer", rid]
    args = [
        sys.executable,
        "-m",
        "intelligence",
        "run",
        "--run-id",
        rid,
    ]
    args.extend(["--backend", req.backend, "--literature", req.literature])
    for flag, value in (("--name", req.name), ("--goal", req.goal),
                        ("--phase", req.phase if req.phase != "explore" else ""),
                        ("--continues", req.continues)):
        if value:
            args.extend([flag, value])
    if req.max_usd is not None:
        args.extend(["--max-usd", str(req.max_usd)])
    return args


def supervise(rid, fd):
    row = store.get(rid)
    req = Request.model_validate_json(row["request"])
    if not preflight(req)["ready"]:
        return "blocked"
    if req.backend in ("live", "gemini"):
        result = subprocess.run(
            [sys.executable, "scripts/bootstrap.py", "--check"],
            cwd=PUB,
            timeout=600,
            check=False,
        )
        if result.returncode:
            return "blocked"
    if store.get(rid)["action"] == "cancel":
        return "cancelled"
    with store.db() as c:
        c.execute(
            "UPDATE runs SET status='running',updated=? WHERE id=?", (store.now(), rid)
        )
    deadline = time.monotonic() + 3600
    proc = subprocess.Popen(
        command(req, rid), cwd=PUB, start_new_session=True, pass_fds=(fd,)
    )
    try:
        while proc.poll() is None:
            store.sync(rid)
            action = store.get(rid)["action"]
            if action == "cancel" or time.monotonic() >= deadline:
                return "cancelled" if action == "cancel" else "timed_out"
            if action:
                pause = action == "pause"
                os.killpg(proc.pid, signal.SIGSTOP if pause else signal.SIGCONT)
                with store.db() as c:
                    c.execute(
                        "UPDATE runs SET status=?,action=NULL,updated=? WHERE id=?",
                        ("paused" if pause else "running", store.now(), rid),
                    )
            time.sleep(0.25)
        status = store.FINAL.get(proc.returncode, "failed")
        if proc.returncode == 1 and req.engine == "intelligence":
            history = store.events(rid)
            if history and history[-1]["type"] == "run.stopped":
                return "stopped"
        if status == "completed" and req.engine == "run_manuscript":
            for name in ("manuscript", "manuscript_plos"):
                store.safe_file(store.directory(row), f"manuscript/{name}.pdf")
        return status
    finally:
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()


if __name__ == "__main__":
    run_id = sys.argv[1]
    result = "failed"
    try:
        result = supervise(run_id, int(sys.argv[2]))
    finally:
        store.finish(run_id, result)
