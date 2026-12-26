"""Offline integration through the actual detached supervisor, launcher and TeX."""

import json
import shutil
import time

import pytest
from fastapi.testclient import TestClient

from . import store
from .api import app
from .intake import FIXTURE, ROOT, Request, preflight
from .worker import command


@pytest.fixture
def client(tmp_path, monkeypatch):
    db = tmp_path / "index.sqlite3"
    monkeypatch.setenv("STUDIO_DB", str(db))
    monkeypatch.setattr(store, "DB", db)
    monkeypatch.delenv("STUB_GOOD", raising=False)
    with TestClient(app) as c:
        yield c


def payload():
    return {
        "engine": "run_manuscript",
        "backend": "stub",
        "config": "development",
        "requestId": "test",
        "researchFolder": str(FIXTURE),
    }


def test_gates(client, tmp_path):
    assert client.get("/api/health").json()["mode"] == "fastapi"
    bad = client.post("/api/runs", json=dict(payload(), apiKey="private"))
    assert bad.status_code == 422 and "private" not in bad.text
    assert client.post("/api/runs", json=dict(payload(), maxUsd=-1)).status_code == 422
    assert not client.post("/api/runs", json=dict(payload(), backend="gemini")).json()[
        "ready"
    ]
    assert client.post("/api/workspace/select", json={"path": str(ROOT)}).is_success
    invalid = dict(payload(), config="manuscript", researchFolder=str(tmp_path))
    assert not client.post("/api/preflight", json=invalid).json()["ready"]
    assert client.post("/api/runs", json=dict(invalid, execute=True)).status_code == 409
    frame = Request(engine="intelligence", backend="offline").resolve()
    assert command(frame, "test")[1:] == [
        "-m",
        "intelligence",
        "run",
        "--run-id",
        "test",
        "--backend",
        "offline",
        "--literature",
        "off",
    ]
    assert not preflight(frame.model_copy(update={"research_folder": str(FIXTURE)}))[
        "ready"
    ]
    assert store.FINAL[3] == "waiting_approval"


def test_reconcile(client):
    with store.db() as c:
        c.execute(
            "INSERT INTO runs VALUES('lost',NULL,'{}','smoke_test/lost','running','','',NULL)"
        )
    store.init()
    assert store.get("lost")["status"] == "interrupted"
    assert store.events("lost")[0]["type"] == "run.failed"
    assert (
        client.post("/api/runs/lost/control", json={"action": "resume"}).status_code
        == 409
    )


def wait_for(client, url, states):
    deadline = time.monotonic() + 180
    while time.monotonic() < deadline:
        data = client.get(url).json()
        if data["status"] in states:
            return data
        assert data["status"] in store.ACTIVE, data["status"]
        time.sleep(0.25)
    pytest.fail("Supervisor timeout")


def test_real_write(client, tmp_path):
    fixture = tmp_path / "prepared"
    shutil.copytree(FIXTURE, fixture)
    shutil.copyfile(
        FIXTURE.parent / "reference_details.json", fixture / "reference_details.json"
    )
    req = dict(payload(), researchFolder=str(fixture))
    assert client.post("/api/runs", json=req).json()["estimate"]["calls"] == 5
    req["execute"] = True
    rid = client.post("/api/runs", json=req).json()["runId"]
    url = "/api/runs/" + rid
    root = store.directory(store.get(rid))
    try:
        assert client.post("/api/runs", json=req).json()["runId"] == rid
        assert (
            client.post("/api/runs", json=dict(req, requestId="second")).status_code
            == 409
        )
        wait_for(client, url, {"running"})
        for action, status in (("pause", "paused"), ("resume", "running")):
            assert client.post(url + "/control", json={"action": action}).is_success
            wait_for(client, url, {status})
        data = wait_for(client, url, {"completed"})
        events = data["events"]
        assert [e["seq"] for e in events] == list(range(1, len(events) + 1))
        starts = [e for e in events if e["type"] == "agent.started"]
        assert len(starts) == 5 and all(
            e["started_at"] == e["ts"] and e["ts"].endswith("Z") for e in starts
        )
        assert any(e["type"] == "gate.rejected" for e in events)
        assert events[-1]["type"] == "run.finished"
        for e in events:
            for a in e["artifacts"]:
                assert {"path", "kind", "label", "sha256"} <= a.keys()
                assert a["path"] in data["artifacts"]
        assert "99.7" not in (root / "manuscript/manuscript.tex").read_text()
        assert client.get(url + "/pdf").content.startswith(b"%PDF")
        assert client.get(url + "/citations").json()[0]["key"] == "Phipson2010"
        usage = client.get(url + "/usage").json()
        assert (
            usage["billed"] is False
            and usage["totalUsd"] > 0
            and len(usage["entries"]) == 5
        )
        (root / "linked.tex").symlink_to(FIXTURE / "idea_sparse.md")
        for path in (
            "linked.tex",
            "../draft.tex",
            str(FIXTURE / "idea_sparse.md"),
            "run.log",
            ".env",
        ):
            assert (
                client.get(url + "/artifact", params={"path": path}).status_code == 404
            )
        assert client.get(url + "/artifact", params={"path": "draft.tex"}).is_success
        store.init()
        raw = client.get(
            url + "/events?format=studio&after=1", headers={"Last-Event-ID": "3"}
        )
        assert [
            json.loads(s[6:]) for s in raw.text.splitlines() if s.startswith("data: ")
        ] == events[3:]
        frames = client.get(url + "/events").text
        assert "id: 1\n" in frames and '"id": "evt_000001"' in frames
        assert client.get(url).json()["events"] == events
    finally:
        if store.get(rid)["status"] not in store.ACTIVE:
            shutil.rmtree(root, ignore_errors=True)


def test_cancel(client):
    rid = client.post("/api/runs", json=dict(payload(), execute=True)).json()["runId"]
    url = "/api/runs/" + rid
    root = store.directory(store.get(rid))
    assert client.post(url + "/control", json={"action": "cancel"}).is_success
    result = wait_for(client, url, {"cancelled"})
    assert result["events"][-1]["type"] == "run.stopped"
    shutil.rmtree(root, ignore_errors=True)


def test_author_gate(client):
    with store.db() as c:
        req = Request(engine="intelligence", backend="offline")
        c.execute(
            "INSERT INTO runs VALUES('author',NULL,?,'intelligence/author','running','','',NULL)",
            (req.model_dump_json(),),
        )
    store.finish("author", store.FINAL[3])
    url = "/api/runs/author"
    assert client.get(url).json()["status"] == "waiting_approval"
    assert client.get(url).json()["events"][-1]["type"] == "run.waiting"
    assert client.post(url + "/control", json={"action": "resume"}).status_code == 409
    assert client.post(url + "/control", json={"action": "accept"}).status_code == 422


def test_only_an_exact_accepted_framing_counts_as_accepted(tmp_path):
    import hashlib

    from . import views

    root = tmp_path.resolve()
    assert views.framing(root) == {"state": "none"}
    body = b'{"title": "t"}'
    (root / "framing.json").write_bytes(body)
    assert views.framing(root)["state"] == "proposed"
    sha = hashlib.sha256(body).hexdigest()
    (root / "decision.json").write_text(json.dumps({"decision": "accept", "by": "A", "framing_sha": sha}))
    (root / "run_manifest.json").write_text('{"status": "waiting"}')
    assert views.framing(root)["state"] == "invalid"
    (root / "run_manifest.json").write_text('{"status": "complete"}')
    ok = views.framing(root)
    assert ok["state"] == "accepted" and ok["by"] == "A" and "does not approve claims" in ok["nextSteps"][-1]
    (root / "framing.json").write_bytes(body + b" ")
    assert views.framing(root)["state"] == "invalid"


def _waiting_run(name, root, status="waiting"):
    """A run row whose directory the dialogue endpoints will read."""
    root.mkdir(parents=True, exist_ok=True)
    (root / "run_manifest.json").write_text(json.dumps({"status": status, "run_id": root.name}))
    with store.db() as c:
        req = Request(engine="intelligence", backend="offline")
        c.execute(
            "INSERT INTO runs VALUES(?,NULL,?,?,'running','','',NULL)",
            (name, req.model_dump_json(), f"intelligence/{root.name}"),
        )


def test_dialogue_endpoints(client, monkeypatch, tmp_path):
    from . import api

    root = tmp_path / "run_talk"
    _waiting_run("talk", root)
    monkeypatch.setattr(api, "get_run_dir", lambda rid: root)
    assert client.get("/api/runs/talk/dialogue").json() == {
        "messages": [], "waiting": True, "ask": "Accept this framing, or revise it?"}
    assert client.post("/api/runs/talk/dialogue", json={"by": "", "text": "hi"}).status_code == 422
    assert client.post("/api/runs/talk/dialogue", json={"by": "A", "text": "   "}).status_code == 422
    r = client.post("/api/runs/talk/dialogue", json={"by": "A. Author", "text": "Leave R3 out."})
    assert r.status_code == 200 and r.json()["answer"] is None          # a statement is recorded, not answered
    r = client.post("/api/runs/talk/dialogue", json={"by": "A. Author", "text": "How many criticisms?"})
    assert "criticisms were recorded" in r.json()["answer"]["text"]     # a question is answered, free
    assert [m["seq"] for m in client.get("/api/runs/talk/dialogue").json()["messages"]] == [1, 2, 3]


def test_a_decision_is_refused_unless_a_person_makes_it(client, monkeypatch, tmp_path):
    """Only the rejection paths are exercised. No agent may post a real decision: it is the author's own act."""
    from . import api

    root = tmp_path / "run_decide"
    _waiting_run("decide", root)
    monkeypatch.setattr(api, "get_run_dir", lambda rid: root)
    assert client.post("/api/runs/decide/decision", json={"by": "  ", "decision": "accept"}).status_code == 422
    assert client.post("/api/runs/decide/decision", json={"by": "A", "decision": "revise", "note": ""}).status_code == 422
    assert client.post("/api/runs/decide/decision", json={"by": "A", "decision": "approve"}).status_code == 422
    (root / "run_manifest.json").write_text(json.dumps({"status": "running"}))
    assert client.post("/api/runs/decide/decision", json={"by": "A", "decision": "accept"}).status_code == 409
    assert not (root / "dialogue.jsonl").exists()                        # nothing was recorded by any of these


def test_programme_and_its_two_author_only_endpoints(client, monkeypatch, tmp_path):
    """Only rejection paths for the author-only posts: no agent approves an inheritance or calls the science done."""
    from . import api

    assert client.get("/api/programme").json().keys() >= {"runs", "satisfied"}
    assert client.post("/api/programme/satisfied", json={"by": " ", "topic": "experiments"}).status_code == 422
    assert client.post("/api/programme/satisfied", json={"by": "A", "topic": "everything"}).status_code == 422

    root = tmp_path / "002-second"
    _waiting_run("second", root, status="proposing")
    monkeypatch.setattr(api, "get_run_dir", lambda rid: root)
    assert client.post("/api/runs/second/carry-forward", json={"by": "  "}).status_code == 422
    (root / "run_manifest.json").write_text(json.dumps({"status": "waiting"}))
    assert client.post("/api/runs/second/carry-forward", json={"by": "A"}).status_code == 409


def test_a_named_run_gets_a_readable_id(tmp_path, monkeypatch):
    from intelligence.programme import next_id

    runs = tmp_path / "intelligence"
    runs.mkdir(parents=True)
    assert next_id(runs, "", "Check the null model at other scales") == "001-check-the-null-model-at-other-scales"
