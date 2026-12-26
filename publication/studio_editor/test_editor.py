import pytest
from fastapi import FastAPI, HTTPException
from fastapi.testclient import TestClient

from . import build, router


@pytest.fixture
def client(tmp_path, monkeypatch):
    def resolve(run):
        if run not in ("test", None):
            raise HTTPException(404)
        return "test", tmp_path
    monkeypatch.setattr(router, "resolve", resolve)
    app = FastAPI()
    app.include_router(router.router, prefix="/api/runs/{run_id}/editor")
    app.include_router(router.aliases)
    return TestClient(app)


ROOT = "/api/runs/test/editor"


def test_revisions(client, tmp_path):
    data = client.get("/api/manuscript").json()
    assert len(data["fixedBlocks"]) == 3 and data["sections"][0]["maxWords"] == 300
    ms = tmp_path / "manuscript"
    ms.mkdir()
    src = ms / "manuscript.tex"
    src.write_text(data["content"])
    tex = src.read_text().replace("{Abstract}", "{Abstract}\nOffline sample.")
    edit = dict(tex=tex, revision=0)
    assert client.put(ROOT + "/source", json=edit).json()["revision"] == 1
    assert client.put(ROOT + "/source", json=edit).status_code == 409
    assert client.get(ROOT + "/source?revision=0").json()["tex"] == data["content"]
    for token in ("author names", "Ethics statement", "Acknowledgments", "Separating"):
        assert client.put("/api/manuscript/draft", json={"content": tex.replace(token, "")}).status_code == 422
    assert client.get(ROOT + "/source").json()["tex"] == tex
    saved = client.put("/api/manuscript/draft", json={"content": tex, "revision": 1}).json()
    assert saved["ok"] and saved["revision"] == 2
    assert client.get(ROOT + "/source?revision=1").json()["tex"] == tex
    assert src.read_text() == data["content"]


def test_local_tex(client, tmp_path):
    tex = client.get(ROOT + "/source").json()["tex"]
    sample = tex.replace("{Abstract}", r"{Abstract}\ifnum\pdfshellescape>0\errmessage{Shell enabled}\fi")
    assert client.put(ROOT + "/source", json=dict(tex=sample, revision=0)).is_success
    result = client.post(ROOT + "/compile").json()
    assert result["ok"], result["errors"] or result["log"][-500:]
    assert client.get(result["pdfUrl"]).content.startswith(b"%PDF-")
    bad = tex.replace("{Abstract}", r"{Abstract}\UndefinedCommand")
    result2 = client.post("/api/manuscript/compile", json={"content": bad}).json()
    assert not result2["ok"] and "Undefined control sequence" in result2["log"]
    assert client.get(result["pdfUrl"]).status_code == 200
    assert not (tmp_path / "manuscript").exists()


def test_timeout(client, monkeypatch):
    monkeypatch.setattr(build, "TIMEOUT", 0.01)
    result = client.post(ROOT + "/compile").json()
    assert not result["ok"] and "exceeded" in result["errors"][0]
    assert client.get(ROOT + "/pdf").status_code == 404


def test_links(client, tmp_path):
    (tmp_path / "editor").symlink_to(tmp_path.parent)
    assert client.get(ROOT + "/source").status_code == 400
