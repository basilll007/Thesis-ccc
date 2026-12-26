"""Adapt the pinned manuscript launcher in its own interpreter."""

import hashlib
import json
import shutil
import sys
import threading
from types import SimpleNamespace

from . import store
from .intake import Request, config, manuscript


def write(rid):
    row = store.get(rid)
    root = store.directory(row)
    req = Request.model_validate_json(row["request"])
    cfg = config(req)
    seq = 0

    lock = threading.Lock()

    def emit(*args, **kwargs):
        with lock:
            return append(*args, **kwargs)

    def append(kind, status, summary, **fields):
        nonlocal seq
        seq += 1
        e = store.event(rid, seq, kind, status, summary, **fields)
        if kind == "agent.started":
            e["started_at"] = e["ts"]
        with (root / "events.jsonl").open("a") as out:
            out.write(json.dumps(e) + "\n")
        return e["ts"]

    def artifact(path):
        if path.is_file():
            info = {
                "path": path.relative_to(root).as_posix(),
                "label": path.name,
                "kind": path.suffix[1:],
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            }
            emit("artifact.ready", "done", "Artifact saved.", artifacts=[info])

    class Meter(manuscript.MeteredClient):
        last = None
        attempt = 0

        def generate_content(self, *args, **kwargs):
            stage = self.stage
            self.attempt = self.attempt + 1 if self.last == stage else 1
            self.last = stage
            name, section = {
                "outline": ("Outline planner", "Whole paper"),
                "introduction": ("Introduction writer", "Introduction"),
                "sections": ("Sections writer", "Whole paper"),
            }.get(
                stage,
                (
                    "Reviewer" if stage.startswith("critique") else "Reviser",
                    "Whole paper",
                ),
            )
            fields = {
                "stage": stage,
                "agent": {"id": stage, "name": name},
                "section": section,
                "attempt": self.attempt,
            }
            start = emit("agent.started", "working", name + " started.", **fields)
            before = self.spent
            try:
                result = super().generate_content(*args, **kwargs)
            except BaseException:
                emit(
                    "agent.failed",
                    "failed",
                    name + " stopped.",
                    started_at=start,
                    **fields,
                )
                raise
            usage = json.loads(self.path.read_text().splitlines()[-1])
            emit(
                "agent.finished",
                "done",
                name + " finished.",
                started_at=start,
                usage={
                    "input": usage["input"],
                    "output": usage["output"],
                    "counted_usd": self.spent - before,
                    "run_counted_usd": self.spent,
                    "cap_usd": None if req.backend == "stub" else self.cap,
                    "billed": False if req.backend == "stub" else None,
                },
                **fields,
            )
            return result

    run = manuscript.run
    compile_tex = manuscript.compile_tex
    loader = manuscript.yaml.safe_load

    def load(stream):
        data = loader(stream)
        return cfg if isinstance(data, dict) and "materials_dir" in data else data

    def build(folder, stem):
        if stem == "manuscript":
            for item in json.loads((root / "worklog.json").read_text()):
                if "accepted" in item:
                    decision = "accepted" if item["accepted"] else "rejected"
                    emit(
                        "gate." + decision,
                        "done",
                        "Revision " + decision + ".",
                        stage=item["step"],
                    )
            artifact(root / "worklog.json")
            artifact(root / "draft.tex")
        start = emit("stage.started", "working", "Building PDF.", stage="build")
        ok, errors = compile_tex(folder, stem)
        emit(
            "stage.finished",
            "done" if ok else "failed",
            "PDF built." if ok else "PDF build failed.",
            stage="build",
            started_at=start,
        )
        if stem != "candidate" and ok:
            artifact(folder / (stem + ".pdf"))
            artifact(folder / (stem + ".tex"))
        return ok, errors

    def execute(*args):
        emit("run.started", "working", "Manuscript run started.")
        if req.profile == "manuscript":
            for name in ("reference_registry.csv", "claims_evidence_matrix.csv"):
                shutil.copyfile(manuscript.PUB / "evidence" / name, root / name)
        stop = threading.Event()

        def pulse():
            while not stop.wait(10):
                emit("heartbeat", "working", "")

        threading.Thread(target=pulse, daemon=True).start()
        try:
            run(*args)
        finally:
            stop.set()

    # Replace module-local bindings only. The launcher still owns copies, guards and cap.
    manuscript.yaml = SimpleNamespace(safe_load=load)
    manuscript.MeteredClient = Meter
    manuscript.compile_tex = build
    manuscript.run = execute
    sys.argv = [
        "run_manuscript.py",
        "--config",
        req.profile,
        "--backend",
        req.backend,
        "--execute",
        "--run-id",
        row["folder"],
    ]
    if req.max_usd is not None:
        sys.argv += ["--max-usd", str(req.max_usd)]
    return manuscript.main()


if __name__ == "__main__":
    sys.exit(write(sys.argv[1]))
