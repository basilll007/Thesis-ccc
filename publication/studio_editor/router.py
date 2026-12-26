"""Immutable editor drafts and build outputs. No upload or engine action."""
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from tempfile import NamedTemporaryFile
from threading import Lock

from fastapi import APIRouter, HTTPException
from fastapi.responses import FileResponse
from pydantic import BaseModel, Field

from .build import PUB, preview
from .metadata import metadata, validate

router = APIRouter()
aliases = APIRouter()
_save_lock = Lock()


class Source(BaseModel):
    tex: str = Field(max_length=2_000_000)
    revision: int = Field(ge=0)


class Draft(BaseModel):
    runId: str | None = None
    content: str = Field(max_length=2_000_000)
    revision: int | None = None


def resolve(run_id):
    from studio.api import get_run_dir, latest_run_id
    if run_id is None:
        run_id = latest_run_id()
    if run_id is None:
        return None, PUB / "runs/.template-editor"
    return run_id, Path(get_run_dir(run_id))


def safe(path):
    if path.is_symlink():
        raise HTTPException(400, "Linked editor paths are unsupported.")
    return path


def paths(run_id):
    rid, root = resolve(run_id)
    ms = safe(safe(root) / "manuscript")
    src = safe(ms / "manuscript.tex")
    if not src.is_file():
        src = PUB / "templates/plos/template.tex"
    folder = safe(root / "editor")
    return rid, ms, src, folder


def revisions(folder):
    return sorted(safe(p) for p in folder.glob("draft-????????.tex")
                  if re.fullmatch(r"draft-\d{8}\.tex", p.name))


def atomic_write(path, content, *, immutable=False):
    with NamedTemporaryFile(dir=path.parent, mode="w", encoding="utf8", delete=False) as f:
        f.write(content)
    tmp = Path(f.name)
    try:
        if immutable:
            path.hardlink_to(tmp)
        else:
            tmp.replace(path)
    except FileExistsError as exc:
        raise HTTPException(409, "A newer draft exists. Reload before saving.") from exc
    finally:
        tmp.unlink(missing_ok=True)


def check(src, tex):
    try:
        validate(src.read_text(encoding="utf8"), tex)
    except ValueError as exc:
        raise HTTPException(422, str(exc)) from exc


def save(run_id, tex, revision):
    rid, _, src, folder = paths(run_id)
    tex = tex.replace("\r\n", "\n")
    check(src, tex)
    with _save_lock:
        folder.mkdir(parents=True, exist_ok=True)
        current = len(revisions(folder))
        if revision is not None and revision != current:
            raise HTTPException(409, "Another draft was saved. Copy your edits before reloading.")
        atomic_write(folder / f"draft-{current + 1:08}.tex", tex, immutable=True)
    return dict(tex=tex, revision=current + 1, runId=rid)


def pdf_route(rid):
    return f"/api/runs/{rid}/pdf" if rid else "/api/manuscript/pdf"


def latest(folder):
    report = safe(folder / "preview.json")
    return json.loads(report.read_text()) if report.is_file() else None


@router.get("/source")
def source(run_id: str, revision: int | None = None):
    _, _, src, folder = paths(run_id)
    drafts = revisions(folder)
    if revision is None:
        revision = len(drafts)
    if not 0 <= revision <= len(drafts):
        raise HTTPException(404, "Unknown revision.")
    path = drafts[revision - 1] if revision else src
    return dict(tex=path.read_text(encoding="utf8"), revision=revision,
                template=src.name == "template.tex", preview=latest(folder))


@router.put("/source")
def put_source(run_id: str, data: Source):
    return save(run_id, data.tex, data.revision)


@aliases.get("/api/manuscript")
def manuscript(runId: str | None = None):
    rid, ms, src, folder = paths(runId)
    drafts = revisions(folder)
    path = drafts[-1] if drafts else src
    tex = path.read_text(encoding="utf8")
    report = latest(folder)
    url = report["pdfUrl"] if report else None
    if not url and safe(ms / "manuscript.pdf").is_file():
        url = pdf_route(rid)
    history = [dict(id=str(i), label=f"Draft {i}" if i else "Original",
                    timestamp=datetime.fromtimestamp(p.stat().st_mtime, timezone.utc).isoformat(),
                    source=p.name) for i, p in enumerate([src, *drafts])]
    return dict(content=tex, revision=len(drafts), runId=rid, isDraftModified=bool(drafts),
                sourcePath=str(path.relative_to(PUB)) if path.is_relative_to(PUB) else path.name,
                pdfAvailable=bool(url), pdfUrl=url, revisions=history, **metadata(tex))


@aliases.put("/api/manuscript/draft")
def draft(data: Draft):
    result = save(data.runId, data.content, data.revision)
    return dict(ok=True, **manuscript(result["runId"]))


def build(run_id, content, revision=None):
    rid, ms, src, folder = paths(run_id)
    check(src, content)
    folder.mkdir(parents=True, exist_ok=True)
    report = preview(ms, folder, content, pdf_route(rid))
    report["revision"] = revision
    atomic_write(folder / "preview.json", json.dumps(report))
    return report


@router.post("/compile")
def compile_run(run_id: str, revision: int | None = None):
    data = source(run_id, revision)
    return build(run_id, data["tex"], data["revision"])


@aliases.post("/api/manuscript/compile")
def compile_content(data: Draft):
    return build(data.runId, data.content.replace("\r\n", "\n"))


@router.get("/pdf")
@aliases.get("/api/runs/{run_id}/pdf")
def pdf(run_id: str, build: str | None = None):
    _, ms, _, folder = paths(run_id)
    return serve_pdf(ms, folder, build)


@aliases.get("/api/manuscript/pdf")
def template_pdf(build: str | None = None):
    root = safe(PUB / "runs/.template-editor")
    return serve_pdf(safe(root / "manuscript"), safe(root / "editor"), build)


def serve_pdf(ms, folder, build):
    if build is None:
        url = (latest(folder) or {}).get("pdfUrl")
        build = url.split("?build=")[-1] if url else None
    if build is not None and not re.fullmatch("[a-f0-9]{32}", build):
        raise HTTPException(400, "Invalid build.")
    path = safe(folder / f"{build}.pdf" if build else ms / "manuscript.pdf")
    if not path.is_file():
        raise HTTPException(404, "No PDF available.")
    return FileResponse(path, media_type="application/pdf", headers={"Cache-Control": "no-store"})
