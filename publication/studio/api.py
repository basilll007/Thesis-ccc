"""Local FastAPI endpoints for Studio. Run from publication/."""

import json
import time
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Literal
from urllib.parse import urlsplit

from fastapi import FastAPI, Header, HTTPException, Query
from fastapi.exceptions import RequestValidationError
from fastapi.responses import FileResponse, JSONResponse, StreamingResponse
from pydantic import BaseModel, ConfigDict
from starlette.middleware.trustedhost import TrustedHostMiddleware

from . import store, views
from .intake import ROOT, Request, manuscript, preflight, supported


@asynccontextmanager
async def lifespan(app):
    store.init()
    views.discover()
    yield


app = FastAPI(lifespan=lifespan)
app.add_middleware(
    TrustedHostMiddleware, allowed_hosts=["localhost", "127.0.0.1", "testserver"]
)


@app.middleware("http")
async def local(request, call_next):
    origin = request.headers.get("origin")
    if origin and urlsplit(origin).hostname not in ("localhost", "127.0.0.1"):
        return JSONResponse({"detail": "Local origin required."}, 403)
    return await call_next(request)


@app.exception_handler(RequestValidationError)
async def invalid(request, exc):
    return JSONResponse(
        {"detail": "Invalid Studio request. Check engine, backend and limit."}, 422
    )


@app.exception_handler(FileNotFoundError)
async def missing(request, exc):
    return JSONResponse({"detail": "Run or artifact unavailable."}, 404)


@app.exception_handler(store.Conflict)
async def conflict(request, exc):
    return JSONResponse({"detail": str(exc)}, 409)


def get_run_dir(run_id: str) -> Path:
    root = store.directory(store.get(run_id))
    if not root.is_dir():
        raise HTTPException(404, "Workspace unavailable.")
    return root


def latest_run_id():
    return next(
        (rid for rid in views.ids() if store.directory(store.get(rid)).is_dir()), None
    )


try:
    from studio_editor.router import aliases, router
except ModuleNotFoundError as exc:
    if exc.name != "studio_editor":
        raise
    router = None

    @app.get("/api/runs/{run_id}/pdf")
    def pdf(run_id: str):
        return FileResponse(
            store.safe_file(get_run_dir(run_id), "manuscript/manuscript.pdf")
        )
else:
    app.include_router(router, prefix="/api/runs/{run_id}/editor")
    app.include_router(aliases)


class Select(BaseModel):
    model_config = ConfigDict(extra="forbid")
    path: str


class Control(BaseModel):
    model_config = ConfigDict(extra="forbid")
    action: Literal["pause", "resume", "cancel"]


class CarryForward(BaseModel):
    """The author approving what a new run inherits. No agent may post this."""

    model_config = ConfigDict(extra="forbid")
    by: str
    drop: list[str] = []
    note: str = ""


class Satisfied(BaseModel):
    """The author recording that a part of the science is settled. No agent may post this."""

    model_config = ConfigDict(extra="forbid")
    by: str
    topic: Literal["experiments", "literature", "framing"] = "experiments"
    note: str = ""


class Said(BaseModel):
    model_config = ConfigDict(extra="forbid")
    by: str
    text: str
    about: Literal["", "framing", "experiments", "criticisms", "references"] = ""


class Decision(BaseModel):
    """An author accepting a framing or asking for a revision. No agent may post this."""

    model_config = ConfigDict(extra="forbid")
    by: str
    decision: Literal["accept", "revise"]
    note: str = ""


def selected():
    with store.db() as c:
        row = c.execute("SELECT value FROM settings WHERE key='folder'").fetchone()
    return row[0] if row else None


@app.get("/api/health")
def health():
    return {
        "status": "ok",
        "mode": "fastapi",
        "repoRoot": str(ROOT),
        "gitHead": manuscript.git("rev-parse", "HEAD"),
        "activeProject": selected() or str(ROOT),
        "capabilities": {
            "sse": True,
            "runControl": True,
            "compileTex": bool(router and manuscript.tex_cmd("pdflatex")),
            "multiProject": False,
        },
    }


@app.post("/api/workspace/select")
def select_workspace(body: Select):
    folder = supported(body.path)
    if not folder:
        raise HTTPException(
            422, "Select the thesis root or a prepared materials folder."
        )
    with store.db() as c:
        c.execute("INSERT OR REPLACE INTO settings VALUES('folder',?)", (str(folder),))
    return {"path": str(folder)}


@app.post("/api/preflight")
def check(body: Request):
    return preflight(body.resolve(selected()))


@app.post("/api/runs")
def run(body: Request):
    if not body.execute:
        return check(body)
    result = store.submit(body.resolve(selected()))
    if "blockers" in result:
        raise HTTPException(409, result["blockers"])
    return result


@app.get("/api/runs")
def runs():
    return {"runs": [views.snapshot(rid, summary=True) for rid in views.ids()]}


@app.get("/api/runs/{run_id}")
def snapshot(run_id: str):
    store.reconcile()
    return views.snapshot(run_id)


@app.post("/api/runs/{run_id}/control")
def control(run_id: str, body: Control):
    return store.control(run_id, body.action)


@app.get("/api/runs/{run_id}/dialogue")
def dialogue(run_id: str):
    from intelligence import engine

    root = get_run_dir(run_id)
    return engine.conversation(root.name, runs=root.parent)


@app.post("/api/runs/{run_id}/dialogue")
def say(run_id: str, body: Said):
    """Record what the author said, and answer a question from the run's own artifacts. Starts nothing."""
    from intelligence import engine

    root = get_run_dir(run_id)
    if not body.by.strip() or not body.text.strip():
        raise HTTPException(422, "A name and a message are required.")
    try:
        return engine.say(root.name, body.by, body.text, body.about, runs=root.parent)
    except ValueError as e:
        raise HTTPException(422, str(e))


@app.post("/api/runs/{run_id}/decision")
def decision(run_id: str, body: Decision):
    """The author's own decision. Resumes the run in a separate process; the stream reports what follows.

    This endpoint exists for a human. No agent working on this project may call it.
    """
    import subprocess
    import sys

    root = get_run_dir(run_id)
    manifest = json.loads((root / "run_manifest.json").read_text(encoding="utf-8"))
    if manifest.get("status") != "waiting":
        raise store.Conflict("This run is not waiting for a decision.")
    if not body.by.strip():
        raise HTTPException(422, "Type your name: a decision is recorded against a person.")
    if body.decision == "revise" and not body.note.strip():
        raise HTTPException(422, "Say what should change.")
    from intelligence import dialogue as dlg

    dlg.append(root, "author", "decision", body.note or "Accepted.", by=body.by, about="framing")
    subprocess.Popen(
        [sys.executable, "-m", "intelligence", "resume", "--run-id", root.name,
         f"--{body.decision}", "--by", body.by.strip(), "--note", body.note],
        cwd=Path(__file__).resolve().parent.parent, start_new_session=True,
        stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    return {"runId": run_id, "decision": body.decision, "by": body.by.strip(), "accepted": True}


@app.get("/api/programme")
def programme():
    """Every run, oldest first: its goal, how it ended, and what it left for the next one."""
    from intelligence import engine

    return engine.history()


@app.post("/api/programme/satisfied")
def satisfied(body: Satisfied):
    """The author's judgement that the experiments are settled. For a human, not for an agent."""
    from intelligence import engine

    if not body.by.strip():
        raise HTTPException(422, "Type your name: this is recorded against a person.")
    return engine.satisfied(body.topic, body.by, body.note)


@app.post("/api/runs/{run_id}/carry-forward")
def carry_forward(run_id: str, body: CarryForward):
    """Approve what this run inherits, and start it. For a human, not for an agent."""
    import subprocess
    import sys

    root = get_run_dir(run_id)
    manifest = json.loads((root / "run_manifest.json").read_text(encoding="utf-8"))
    if manifest.get("status") != "proposing":
        raise store.Conflict("This run is not waiting for a carry-forward decision.")
    if not body.by.strip():
        raise HTTPException(422, "Type your name: this is recorded against a person.")
    args = [sys.executable, "-m", "intelligence", "carry", "--run-id", root.name, "--by", body.by.strip()]
    for item in body.drop:
        args += ["--drop", item]
    if body.note:
        args += ["--note", body.note]
    subprocess.Popen(args, cwd=Path(__file__).resolve().parent.parent, start_new_session=True,
                     stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return {"runId": run_id, "by": body.by.strip(), "dropped": body.drop, "accepted": True}


@app.get("/api/runs/{run_id}/usage")
def usage(run_id: str):
    return views.usage(store.get(run_id))


@app.get("/api/runs/{run_id}/citations")
def citations(run_id: str):
    return snapshot(run_id)["citations"]


@app.get("/api/runs/{run_id}/artifact")
def artifact(run_id: str, path: str):
    root = get_run_dir(run_id)
    if path not in views.artifacts(root):
        raise FileNotFoundError
    file = store.safe_file(root, path)
    return FileResponse(
        file,
        headers={
            "X-Content-Type-Options": "nosniff",
            "Content-Security-Policy": "sandbox",
        },
    )


@app.get("/api/runs/{run_id}/events")
def stream(
    run_id: str,
    after: int = Query(0, ge=0),
    last_event_id: int = Header(0, ge=0),
    format: Literal["studio", "frontend"] = "frontend",
):
    store.get(run_id)

    def follow(cursor):
        heartbeat = time.monotonic()
        while True:
            store.reconcile()
            row = store.get(run_id)
            store.sync(run_id)
            for item in store.events(run_id, cursor):
                cursor = item["seq"]
                data = item if format == "studio" else views.to_frontend_frame(item)
                yield f"id: {cursor}\ndata: {json.dumps(data)}\n\n"
            if row["status"] not in store.ACTIVE:
                return
            if time.monotonic() - heartbeat >= 10:
                yield ": keepalive\n\n"
                heartbeat = time.monotonic()
            time.sleep(0.4)

    return StreamingResponse(
        follow(max(after, last_event_id)),
        media_type="text/event-stream",
        headers={"Cache-Control": "no-cache", "X-Accel-Buffering": "no"},
    )
