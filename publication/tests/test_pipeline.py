"""Offline tests. Run: python -X utf8 -m pytest tests -q   (no API calls, about a minute)"""
import json, os, subprocess, sys, uuid, shutil
from pathlib import Path
from types import SimpleNamespace as NS
import pytest
PUB = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PUB / "scripts"))
import check_manuscript as cm, claims, common, run_manuscript as rm

TPL = (PUB / "templates/plos/template.tex").read_text(encoding="utf-8")


def cli(script, *a, **env):
    return subprocess.run([sys.executable, "-X", "utf8", str(PUB / "scripts" / script), *a], capture_output=True, text=True,
                          encoding="utf-8", env={**os.environ, **env}, cwd=PUB)


def test_claims_render_and_match_matrix():
    import validate_evidence as ve
    assert ve.problems() == []


def test_altered_value_is_detected(monkeypatch):
    import validate_evidence as ve
    monkeypatch.setitem(claims.CLAIMS[2]["vals"], "q", (lambda: 6, "d"))
    assert any(p.startswith("C03") for p in ve.problems())


def test_number_tracing():
    ev = "z=67.37, q=0.584, rate 0.231, 7,163 cells"
    assert common.untraced("There were 7{,}163 cells, 23.1\\% and $q=0.58$.", ev) == []
    assert common.untraced("Accuracy was 99.7\\%.", ev) == [99.7]


def test_author_block_and_preamble_are_restored():
    bad = TPL.replace("[PENDING: author names", "Jane Doe [").replace("\\usepackage{cite}", "")
    assert rm.restore_fixed(bad, TPL) == TPL
    cut = TPL.replace("%%FIXED-END ending\n", "").replace("%%FIXED-START declarations\n", "")
    out = rm.restore_fixed(cut, TPL)  # damaged markers: blocks come back once each
    assert sorted(m[1] for m in rm.BLOCK.finditer(out)) == ["authors", "declarations", "ending"]
    assert out.count("Ethics statement") == out.count("section*{Acknowledgments}") == 1
    with pytest.raises(ValueError):
        rm.restore_fixed("only a fragment", TPL)


def meter(tmp_path, cap):
    prices = {"m": {"input": 1.0, "output": 10.0}}
    resp = NS(text="x", usage_metadata=NS(prompt_token_count=100, candidates_token_count=1000, thoughts_token_count=500))
    calls = []
    inner = NS(models=NS(generate_content=lambda **k: calls.append(1) or resp))
    return rm.MeteredClient(inner, dict(max_output_tokens=2000, temperature=0), prices, cap, tmp_path / "u.jsonl"), calls


def test_spend_cap_stops_before_the_call(tmp_path):
    cfg = lambda: NS(system_instruction="", tools=None)
    m, calls = meter(tmp_path, 0.03)
    m.generate_content("m", "hello", cfg())
    assert m.spent == pytest.approx(0.0151)
    with pytest.raises(rm.SpendCapReached):
        m.generate_content("m", "hello", cfg())
    assert len(calls) == 1
    m2, _ = meter(tmp_path, 0.03)
    assert m2.spent == pytest.approx(0.0151)  # a resumed run keeps its spending
    with pytest.raises(rm.SpendCapReached):
        m2.generate_content("m", "x", NS(system_instruction="", tools=["search"]))


def test_redaction(monkeypatch):
    monkeypatch.setenv("GEMINI_API_KEY", "not-a-real-key-123")
    assert "123" not in rm.redact("key=not-a-real-key-123")
    assert "AIza" not in rm.redact("AIza" + "x" * 35)


def test_manuscript_mode_is_blocked_without_prerequisites():
    r = cli("run_manuscript.py", "--config", "manuscript", "--execute", GEMINI_API_KEY="", MATERIALS_DISCLOSURE_AUTHORISED="no")
    assert r.returncode == 2 and "GEMINI_API_KEY is not set" in r.stdout and "disclosure" in r.stdout and "--max-usd" in r.stdout


@pytest.mark.parametrize("good", [False, True])
def test_offline_end_to_end(good):
    rid = f"smoke_test/pytest-{uuid.uuid4().hex[:8]}"
    env = {"STUB_GOOD": "1"} if good else {}
    a = ("run_manuscript.py", "--config", "development", "--backend", "stub", "--execute", "--run-id", rid)
    r = cli(*a, **env)
    rd = PUB / "runs" / rid
    try:
        assert r.returncode == 0, r.stdout + r.stderr
        tex = (rd / "manuscript/manuscript.tex").read_text(encoding="utf-8")
        assert "Jane Invented" not in tex and "booktabs" not in tex and "99.7" not in tex
        assert (rd / "manuscript/manuscript_plos.pdf").exists()
        assert "includegraphics" not in (rd / "manuscript/manuscript_plos.tex").read_text(encoding="utf-8")
        assert json.loads((rd / "worklog.json").read_text())[-1]["accepted"] is good
        c = cli("check_manuscript.py", str(rd / "manuscript/manuscript.tex"))
        assert c.returncode == 0 and "never submit" in c.stdout, c.stdout
        n = len(open(rd / "usage.jsonl").readlines())
        assert cli(*a).returncode != 0                      # never overwrites
        if good:
            assert cli(*a, "--resume", **env).returncode == 0
            assert len(open(rd / "usage.jsonl").readlines()) == n  # resume makes no new calls
    finally:
        shutil.rmtree(rd, ignore_errors=True)


def test_checker_flags_problems():
    tex = TPL.replace("\\section*{Results}\n", "\\section*{Results}\nHypoxia predicts survival, AUC 0.987~\\cite{Fake2020}.\n\\section*{Conclusion}\n")
    F, O = cm.check(tex, "", set())
    s = "\n".join(F + O)
    for x in ("0.987", "Fake2020", "Conclusion", "author summary", "out of scope", "placeholder"):
        assert x in s
