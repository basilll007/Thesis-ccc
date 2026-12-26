"""Offline tests: no network, no keys, no spend.  python -m pytest intelligence/tests -q   (from publication/)"""
import csv
import json
import subprocess
from types import SimpleNamespace as NS

import pytest
import yaml

from intelligence import PUB, REPO, contracts as c, critic, engine, events, experiments, framing, knowledge, literature as lit, llm, repository
from intelligence.memory import Memory
from run_manuscript import SpendCapReached

CFG = yaml.safe_load((PUB / "config/intelligence.yaml").read_text())
rows = lambda p: list(csv.DictReader(open(PUB / p, encoding="utf-8")))
CLAIMS = rows("evidence/claims_evidence_matrix.csv")
EXPS = rows("audit/experiment_status.csv")
FIGS = rows("evidence/figure_manifest.csv")
KEYS = {r["key"] for r in rows("evidence/reference_registry.csv")}
CRIT = [k.model_dump() for k in critic.from_reviews(PUB / "reviews")]


# ------------------------------------------------------------------ memory and repository
def test_memory_marks_insights_stale_and_resolves_criticisms(tmp_path):
    m = Memory(tmp_path / "m.db")
    f = dict(path="docs", digest="a", files=1, subfolders=[])
    m.save_folders([f]); m.save_insight("docs", "a", {"purpose": "null models"}, "x")
    assert not m.folder("docs")["insight_stale"]
    m.save_folders([dict(f, digest="b")])
    assert m.folder("docs")["insight_stale"] and m.folder("docs")["insight"]["purpose"] == "null models"
    assert [h["id"] for h in m.search("null model")] == ["folder:docs"]
    a, b = dict(id="A", raised_by="rule:x"), dict(id="L", raised_by="llm:y")
    assert m.save_criticisms([a, b], "r1", {"rule", "llm"})["new"] == 2
    # A run without a model says nothing about the model's criticism, so only the rule's one is resolved.
    assert m.save_criticisms([], "r2", {"rule"})["resolved"] == 1
    assert {r["id"]: r["state"] for r in m.q("SELECT id, state FROM criticisms")} == {"A": "resolved", "L": "open"}


def test_listing_is_incremental_and_never_sees_private_files(tmp_path):
    run = lambda *a: subprocess.run(["git", "-C", str(tmp_path), "-c", "user.name=t", "-c", "user.email=t@example.org", *a], check=True, capture_output=True)
    for p, t in {"a/x.md": "# T\n\nhello", "a/b/t.csv": "p_value,z\n0.1,2\n", "Papers/s.md": "secret", ".env": "K=1", "data/raw.csv": "1", ".gitignore": "data/\n"}.items():
        (tmp_path / p).parent.mkdir(parents=True, exist_ok=True); (tmp_path / p).write_text(t)
    run("init", "-q"); run("add", "-A"); run("commit", "-qm", "x")
    ls = lambda: {f["path"]: f for f in repository.listing(tmp_path, ["Papers/", ".env"], [])}
    one = ls()
    assert set(one) == {"a/x.md", "a/b/t.csv", ".gitignore"} and all(f["tracked"] for f in one.values())
    recs = [repository.analyse(tmp_path, f, 10**6) for f in one.values()]
    root1 = {d["path"]: d for d in repository.folders(recs)}
    assert root1["."]["files"] == 3 and root1["a"]["tables_with_tests"] == 1
    (tmp_path / "a/b/t.csv").write_text("p_value,z\n0.2,2\n")
    two = ls()
    assert two["a/x.md"]["blob"] == one["a/x.md"]["blob"] and two["a/b/t.csv"]["blob"] != one["a/b/t.csv"]["blob"]
    assert not two["a/b/t.csv"]["tracked"]                 # modified content is not public yet
    root2 = {d["path"]: d["digest"] for d in repository.folders([repository.analyse(tmp_path, f, 10**6) for f in two.values()])}
    assert root2["a"] != root1["a"]["digest"] and root2["."] != root1["."]["digest"]


# ------------------------------------------------------------------ graph and experiments
def test_trace_and_impact_report_the_weakest_link():
    files = [dict(path=p, kind="script" if p.endswith(".py") else "table", tracked=True, blob="1", paths=l) for p, l in [
        ("src/pdac/phaseD2_tumour_level.py", ["results/in.csv"]), ("results/in.csv", []), ("results/pdac/phaseD/tumour_level_headline_summary.csv", [])]]
    n, e = knowledge.build(files, [], CLAIMS, [], [], [], [], [])
    got = {x["dst"] for x in knowledge.trace(n, e, "claim:C08")}
    assert {"file:results/pdac/phaseD/tumour_level_headline_summary.csv", "file:src/pdac/phaseD2_tumour_level.py"} <= got
    direct = {x["id"]: x["basis"] for x in knowledge.impact(n, e, "src/pdac/phaseD2_tumour_level.py")}
    assert direct == {"claim:C08": "registry", "claim:C09": "registry"}
    assert {x["basis"] for x in knowledge.impact(n, e, "results/in.csv")} == {"code"}


def test_selection_never_promotes_past_the_registry():
    files = [dict(path=x["location"].rstrip("/") + "/f", tracked=True) for x in EXPS] + [dict(path=x["location"], tracked=True) for x in EXPS]
    d = {x.experiment_id: x for x in experiments.decide(EXPS, CLAIMS, files, CFG["experiments"])}
    order = experiments.ORDER.index
    for x in EXPS:
        assert order(d[x["experiment_id"]].role) <= order(experiments.REGISTRY[x["used_in_manuscript"]])
        if x["status"] in ("NOT_REPRODUCIBLE", "PRELIMINARY", "IN_PROGRESS"):
            assert d[x["experiment_id"]].role == "exclude" and d[x["experiment_id"]].vetoes
    assert d["E05"].role == "main" and d["E28"].role == "exclude"


# ------------------------------------------------------------------ criticism
def test_withdrawn_claims_are_found_but_corrections_are_not(tmp_path):
    bad, fixed = "Hypoxia is an independently validated prognostic association.", "These are **invalid**:\n\n1. HR 1.367 [1.191, 1.570]"
    (tmp_path / "F.md").write_text("x\n" + bad); (tmp_path / "C.md").write_text(fixed)
    files = [dict(path=p, kind="document") for p in ("F.md", "C.md")]
    out = critic.withdrawn(tmp_path, files, CFG["withdrawn_signatures"])
    assert [k.evidence for k in out] == [["F.md:2"]]
    (tmp_path / "F.md").write_text("WITHDRAWN: " + bad)
    assert critic.withdrawn(tmp_path, files, CFG["withdrawn_signatures"]) == []


def test_model_criticism_without_valid_evidence_is_discarded():
    i = dict(severity="high", category="statistical", problem="p", resolution="r", fix_by="text")
    ans = critic.ModelIssues(issues=[dict(i, evidence=["C08"]), dict(i, evidence=["C99"])])
    keep, dropped = critic.from_model(NS(ask=lambda *a: ans, roles=dict(critic="m")), "", {"C08"})
    assert len(keep) == 1 and dropped == 1


# ------------------------------------------------------------------ framing gate
def base():
    return framing.baseline(CFG, CLAIMS, CRIT, {"segmentation_spillover": ["Mitchel2025"]}, [])


def test_configured_framing_passes_and_covers_every_main_claim():
    fr = base()
    assert framing.gate(fr, CLAIMS, KEYS, CRIT) == []
    used = [i for s in fr.sections for st in s.statements if st.kind == "result" for i in st.claim_ids]
    assert sorted(used) == [f"C{n:02d}" for n in range(1, 15)]
    assert any(m.startswith("C17") for m in fr.must_not_claim)


def _sec(fr, h): return next(s for s in fr.sections if s.heading == h)


def _dup(section):
    """The same registered claim printed twice."""
    section.statements.append(section.statements[0].model_copy(deep=True))


@pytest.mark.parametrize("why, change", [
    ("number", lambda f: setattr(f, "contribution", "We analysed 412 tumours.")),
    ("number", lambda f: setattr(_sec(f, "Interpretation").statements[0], "text", "It held in 12 of 13 tumours.")),
    ("excluded", lambda f: setattr(_sec(f, "Interpretation").statements[0], "claim_ids", ["C17"])),
    ("differs from its registered", lambda f: setattr(_sec(f, "Unadjusted associations accept decoys").statements[0], "text", "All decoys failed.")),
    ("causal", lambda f: setattr(f, "title", "Fibroblast CXCL12 drives T-cell exclusion")),
    ("superiority", lambda f: setattr(f, "contribution", "This approach outperforms current tools.")),
    ("absence", lambda f: setattr(_sec(f, "Interpretation").statements[1], "text", "There is an absence of signal in small sections.")),
    ("survival", lambda f: setattr(f, "question", "Does hypoxia predict survival?")),
    ("not stated as a limitation", lambda f: _sec(f, "Limitations").statements.pop(0)),
    ("without a verified citation", lambda f: setattr(_sec(f, "Introduction").statements[0], "citation_keys", [])),
    ("is not verified", lambda f: setattr(_sec(f, "Introduction").statements[0], "citation_keys", ["Invented2024"])),
    ("missing from Results", lambda f: _sec(f, "Planted effects show when the test has power").statements.clear()),
    ("appears 2 times", lambda f: _dup(_sec(f, "Planted effects show when the test has power"))),
    ("unit 'tumour'", lambda f: setattr(_sec(f, "Interpretation").statements[2], "text", "Which tumours pass depends on the null model.")),
    ("rests on no claim", lambda f: setattr(_sec(f, "Interpretation").statements[0], "claim_ids", [])),
])
def test_gate_rejects(why, change):
    fr = base()
    change(fr)
    assert any(why in x["reason"] for x in framing.gate(fr, CLAIMS, KEYS, CRIT)), why


# ------------------------------------------------------------------ literature
def paper(**k):
    return c.Paper(**{**dict(title="A title", source="s1"), **k}).model_dump()


def test_merge_joins_sources_and_keeps_retractions():
    m = lit.merge([("t", paper(doi="10.1/a", is_retracted=False)), ("u", paper(source="s2", abstract="text")), ("t", paper(source="s3", doi="10.1/a", is_retracted=True))])
    assert list(m) == ["10.1/a"]
    p = m["10.1/a"]
    assert p["sources"] == ["s1", "s2", "s3"] and p["topics"] == ["t", "u"] and p["abstract"] == "text" and p["is_retracted"]
    assert lit.rank(m, dict(groups=[["title"]])) == []      # a retracted paper is never proposed


def test_author_names_from_different_sources_agree():
    assert [lit.family(n) for n in ("Zhuang, Haotian", "Haotian Zhuang", "Zhuang H", "van der Maaten L", "")] == ["Zhuang", "Zhuang", "Zhuang", "van der Maaten", ""]
    m = lit.merge([("t", paper(doi="10.1/a", source="openalex", source_id="W1", authors=["Haotian Zhuang"])), ("t", paper(doi="10.1/a", source="crossref", source_id="x", authors=["Zhuang, Haotian"]))])
    assert m["10.1/a"]["authors"] == ["Zhuang, Haotian"] and m["10.1/a"]["source_id"] == "W1"


def test_support_needs_a_real_quote_and_lexical_match_is_never_support():
    k = c.CitationCheck(key="k", doi="d", status="VERIFIED", statement="segmentation errors matter")
    ab = "We show that segmentation errors assign transcripts to neighbouring cells."
    assert lit.assess_support(k, ab, [["segmentation"]]).support == "needs_reading"
    says = lambda q: NS(ask=lambda *a: lit.SupportAnswer(support="supported", quote=q))
    assert lit.assess_support(k, ab, [["x"]], says("segmentation errors assign transcripts")).support == "supported"
    assert lit.assess_support(k, ab, [["x"]], says("a sentence the abstract lacks")).support == "needs_reading"


# ------------------------------------------------------------------ models
def reply(text, i=100, o=50, cut=False):
    return NS(text=text, truncated=cut, usage_metadata=NS(prompt_token_count=i, candidates_token_count=o, thoughts_token_count=0))


def models(tmp_path, fn, cap=10.0):
    return llm.Models(CFG, dict(CFG["models"]["roles"]), cap, tmp_path / "u.jsonl", NS(models=NS(generate_content=fn)))


def test_model_layer_blocks_leaks_and_counts_every_attempt(tmp_path):
    sent = []
    m = models(tmp_path, lambda **k: sent.append(k) or reply("{}", cut=len(sent) == 1))
    for leak in ("key sk-" + "a" * 30, "mail someone@example.org"):
        with pytest.raises(llm.ModelFailure):
            m.ask("critic", "s", "sys", leak, framing.Objections)
    assert sent == []
    with pytest.raises(llm.ModelFailure):                   # truncated, then the wrong shape
        m.ask("critic", "s", "sys", "ok", framing.Objections)
    assert len(sent) == 2 and len((tmp_path / "u.jsonl").read_text().splitlines()) == 2


def test_spend_cap_and_missing_price_stop_before_sending(tmp_path):
    never = lambda **k: pytest.fail("sent")
    with pytest.raises(SpendCapReached):
        models(tmp_path, never, cap=0.0001).ask("critic", "s", "sys", "hi", framing.Objections)
    m = models(tmp_path, never)
    m.roles["critic"] = "gpt-unknown"
    with pytest.raises(SpendCapReached):
        m.ask("critic", "s", "sys", "hi", framing.Objections)


def test_roles_fall_back_and_say_so():
    roles, notes = llm.resolve_roles(CFG, {"openai"})
    assert {llm.provider(x) for x in roles.values()} == {"openai"} and any("not independent" in n for n in notes)
    roles, notes = llm.resolve_roles(CFG, {"openai", "gemini"})
    assert llm.provider(roles["critic"]) != llm.provider(roles["framer"]) and notes == []


def test_live_run_without_key_or_limit_is_blocked(tmp_path, monkeypatch):
    monkeypatch.setattr(llm, "load_env", lambda: None)
    for k in (*llm.KEYS.values(), "MATERIALS_DISCLOSURE_AUTHORISED"):
        monkeypatch.delenv(k, raising=False)
    r = engine.run("x", backend="live", runs=tmp_path / "runs", root=tmp_path / "st")
    assert r["exit_code"] == 2 and any("max-usd" in b for b in r["blockers"]) and not (tmp_path / "runs").exists()


# ------------------------------------------------------------------ whole engine
class Source:
    name = "fake"
    def __init__(self): self.calls = []
    def search(self, q, limit=25):
        self.calls.append(q)
        return [c.Paper(title=f"Paper on {q}", source="fake", doi=f"10.1/{len(q)}", authors=["Doe, J"], year=2024, abstract=q)]
    def references(self, p, limit=50): return []
    def cited_by(self, p, limit=50): return []


class Down(Source):
    name = "down"
    def search(self, q, limit=25): raise c.SourceUnavailable("offline")


SECRET_TEXT = "Purple calibration walrus"


def answer(state):
    """A model that first breaks the evidence rules, then behaves; and one reviewer objection."""
    good = dict(title="Matched baselines show what spatial scores support", question="What is specific to proximity?", contribution=SECRET_TEXT,
                gap="Scores are usually reported without a matched baseline.", result_headings=[f"Finding {w}" for w in ("one", "two", "three", "four", "five", "six")],
                interpretation=[dict(text="The edge score resembles the cell-type product.", claim_ids=["C08"])], limitations=[])

    def fn(model, contents, config):
        name = json.loads(config.system_instruction.rsplit("JSON schema:\n", 1)[1])["title"]
        state.setdefault("asked", []).append((name, model))
        n = sum(a == name for a, _ in state["asked"])
        out = dict(Insight=dict(purpose="p", main_results=[], open_questions=[]), Queries=dict(queries=["another query here"]),
                   SupportAnswer=dict(support="unsupported", quote=""), ModelIssues=dict(issues=[]),
                   Proposal=dict(good, contribution="We outperform every tool on 999 tumours.") if n == 1 else good, Objections=dict(objections=[]))[name]
        return reply(json.dumps(out))
    return NS(models=NS(generate_content=fn))


@pytest.fixture
def small(monkeypatch):
    """The real evidence layer, but only a few repository files, and no network for DOI checks."""
    real = repository.listing
    monkeypatch.setattr(repository, "listing", lambda *a: [f for f in LISTING(real, a) if f["path"].startswith(("docs/", "FINDINGS", "results/pdac/phaseD/"))])
    monkeypatch.setattr(lit.vr, "check", lambda row: (dict(row, status="VERIFIED", problems=""), dict(abstract="abc")))


_cache = {}
def LISTING(real, a):
    if "x" not in _cache:
        _cache["x"] = real(*a)
    return [dict(f) for f in _cache["x"]]


def log(rd):
    return [json.loads(x) for x in open(rd + "/events.jsonl")]


def test_offline_run_waits_for_the_author_then_completes(tmp_path, small):
    kw = dict(runs=tmp_path / "runs", root=tmp_path / "st")
    src = Source()
    r = engine.run("a", literature="online", sources=[src, Down()], **kw)
    assert (r["status"], r["exit_code"]) == ("waiting", 3), r
    rd = tmp_path / "runs/a"
    cov = json.loads((rd / "literature_coverage.json").read_text())
    assert cov["rounds"] == CFG["limits"]["literature_rounds"] and cov["unanswered"] > 0
    assert any("unanswered" in n for n in r["notes"])
    assert "FINDINGS.md:16" in str(json.loads((rd / "criticisms.json").read_text()))
    assert not (rd / "idea_sparse.proposed.md").exists()
    assert engine.resume("a", **kw)["exit_code"] == 2                       # needs a decision
    assert engine.resume("a", "accept", **kw)["exit_code"] == 2             # needs a name
    assert engine.resume("a", "revise", by="Author", note="n", sources=[], **kw)["status"] == "waiting"
    r = engine.resume("a", "accept", by="Author", sources=[], **kw)
    assert r["exit_code"] == 0 and (rd / "idea_sparse.proposed.md").exists()
    ev = log(str(rd))
    assert [e["seq"] for e in ev] == list(range(1, len(ev) + 1)) and r["last_seq"] == len(ev)
    assert [d["decision"] for d in Memory(tmp_path / "st/research.db").decisions()] == ["revise", "accept"]
    for e in ev:
        c.to_frontend_frame(e)
    # Memory carries over: a second run has nothing to re-read, and cached mode asks no source.
    before = len(src.calls)
    r2 = engine.run("b", literature="cached", sources=[src], **kw)
    assert r2["status"] == "waiting" and json.loads((tmp_path / "runs/b/scan.json").read_text())["changed"] == 0 and len(src.calls) == before
    assert json.loads((tmp_path / "runs/b/literature_coverage.json").read_text())["papers"] == cov["papers"]


def test_live_run_rejects_a_bad_proposal_and_hides_model_text(tmp_path, small):
    st = {}
    r = engine.run("l", backend="live", literature="off", max_usd=50, inner=answer(st), runs=tmp_path / "runs", root=tmp_path / "st")
    assert r["status"] == "waiting", r
    rd = tmp_path / "runs/l"
    fr = json.loads((rd / "framing.json").read_text())
    assert fr["contribution"] == SECRET_TEXT and "999" not in json.dumps(fr)
    faults = json.loads((rd / "framing_attempt1.json").read_text())["faults"]
    assert {"number 999 is not in the cited claims"} <= {f["reason"] for f in faults}
    asked = dict(st["asked"])
    assert llm.provider(asked["Proposal"]) != llm.provider(asked["Objections"])
    text = (rd / "events.jsonl").read_text()
    assert SECRET_TEXT not in text and "outperform" not in text
    assert [e["type"] for e in log(str(rd)) if e["type"].startswith("gate")] == ["gate.rejected", "gate.accepted"]


def test_spend_cap_stops_and_resume_continues_without_repeating_work(tmp_path, small):
    kw = dict(inner=answer({}), runs=tmp_path / "runs", root=tmp_path / "st")
    r = engine.run("s", backend="live", literature="off", max_usd=0.0001, **kw)
    assert (r["status"], r["exit_code"]) == ("stopped", 1) and "spending limit" in r["blockers"][0]
    r = engine.resume("s", max_usd=50, **kw)
    assert r["status"] == "waiting", r
    scans = [e for e in log(str(tmp_path / "runs/s")) if e["type"] == "agent.started" and e["agent"]["id"] == "scan"]
    assert len(scans) == 1


def test_event_log_repairs_a_torn_line(tmp_path):
    ev = events.EventLog(tmp_path, "r")
    ev.emit("run.started")
    with open(ev.path, "a") as f:
        f.write('{"seq": 2, "ty')
    assert events.EventLog(tmp_path, "r").emit("heartbeat")["seq"] == 2


def test_run_id_cannot_leave_the_runs_folder(tmp_path):
    with pytest.raises(ValueError):
        engine.run("../x", runs=tmp_path)


# ------------------------------------------------------------------ talking to a paused run
def test_dialogue_round_trip(tmp_path):
    from intelligence import dialogue
    dialogue.append(tmp_path, "author", "note", "Drop the second interpretation.", by="A. Author")
    dialogue.append(tmp_path, "engine", "answer", "Noted.")
    msgs = dialogue.read(tmp_path)
    assert [m["seq"] for m in msgs] == [1, 2]
    assert dialogue.instructions(tmp_path) == "- Drop the second interpretation."   # only the author's words


def test_dialogue_rejects_empty_and_unknown(tmp_path):
    from intelligence import dialogue
    with pytest.raises(ValueError):
        dialogue.append(tmp_path, "author", "note", "   ")
    with pytest.raises(ValueError):
        dialogue.append(tmp_path, "reviewer2", "note", "hello")


def test_answer_is_free_and_grounded(tmp_path):
    from intelligence import dialogue
    art = {"criticisms.json": [dict(id="M1", severity="high", problem="The null model assumes one scale.",
                                    resolution="Plant gradients at other scales.")],
           "stop_reasons.json": {"experiments": "Stopped at the cap of 3."}}
    assert "null model assumes one scale" in dialogue.answer(tmp_path, "What is M1 about?", art)
    assert "Stopped at the cap of 3." in dialogue.answer(tmp_path, "Why did you stop?", art)
    assert "I can answer" in dialogue.answer(tmp_path, "Write my discussion for me.", art)   # no invention


# ------------------------------------------------------------------ stopping criteria
def _crit(i, sev, cat="evidence", fix="text", problem=None, raised_by="rule"):
    return dict(id=i, severity=sev, category=cat, fix_by=fix, problem=problem or f"Problem {i} in the evidence.",
                resolution="", raised_by=raised_by, evidence=[], shown=True, withheld="")


def test_criticism_stops_and_says_why():
    cfg = {"limits": {"criticisms_medium_shown": 2}}
    items = [_crit("H1", "high"), _crit("H2", "high"), *[_crit(f"M{i}", "medium") for i in range(4)],
             _crit("L1", "low"), _crit("D1", "high")]
    items.append(_crit("DUP", "medium", problem="Problem M0 in the evidence.", raised_by="llm:framer"))
    out, why = critic.material(items, cfg, dismissed={"D1"})
    shown = {k["id"] for k in out if k["shown"]}
    assert "H1" in shown and "H2" in shown                      # high severity is never withheld
    assert "D1" not in shown                                     # dismissed stays dismissed
    assert "L1" not in shown and len(shown & {"M0", "M1", "M2", "M3"}) == 2 and "DUP" not in shown
    assert {k["id"] for k in out if k["withheld"] == "the same criticism was already raised by another source"} == {"DUP"}
    assert "2 high and 2 medium" in why


def test_experiment_portfolio_stops_at_the_cap():
    cfg = {"limits": {"experiments_recommended": 2}}
    crit = [_crit("M1", "high"), _crit("M2", "high"), _crit("M3", "high"), _crit("G1", "high", cat="governance")]
    prop = [dict(id="R1", experiment="a", unlocks="", effort="Hours", blocker="none", addresses=["M1"], priority=3.0),
            dict(id="R2", experiment="b", unlocks="", effort="Hours", blocker="none", addresses=["M2"], priority=2.0),
            dict(id="R3", experiment="c", unlocks="", effort="Days", blocker="none", addresses=["M3"], priority=1.0),
            dict(id="R4", experiment="d", unlocks="", effort="Hours", blocker="Needs a new cohort", addresses=["M3"], priority=0.9),
            dict(id="R5", experiment="e", unlocks="", effort="Hours", blocker="none", addresses=["M1"], priority=0.5)]
    chosen, why = experiments.portfolio(prop, crit, cfg)
    assert [c["id"] for c in chosen] == ["R1", "R2"]
    assert [p["status"] for p in prop if p["id"] == "R5"] == ["deferred"]     # answers nothing new
    assert [p["status"] for p in prop if p["id"] == "R4"] == ["blocked"]
    assert "cap of 2" in why and "M3" in why
    assert "G1" not in why                                                     # no experiment answers governance


def test_no_experiment_needed_when_nothing_is_open():
    cfg = {"limits": {"experiments_recommended": 3}}
    chosen, why = experiments.portfolio(
        [dict(id="R1", experiment="a", unlocks="", effort="Hours", blocker="none", addresses=[], priority=1.0)],
        [_crit("G1", "high", cat="editorial")], cfg)
    assert chosen == [] and "no high-severity criticism is open" in why


# ------------------------------------------------------------------ runs as a programme
def test_run_names_are_ordered_and_readable(tmp_path):
    from intelligence import programme
    (tmp_path / "001-first").mkdir(parents=True)
    (tmp_path / "20261225-093000-offline").mkdir()                       # an older run, ignored by numbering
    assert programme.next_id(tmp_path, "", "Test whether the null holds at 50 um") == "002-test-whether-the-null-holds-at-50-um"
    assert programme.next_id(tmp_path, "Null model!", "") == "002-null-model"


def test_a_chained_run_does_nothing_until_the_author_approves(tmp_path, small):
    kw = dict(runs=tmp_path / "runs", root=tmp_path / "st")
    first = engine.run(backend="offline", literature="off", name="first", goal="Find the weak points", **kw)
    assert first["run_id"] == "001-first" and first["status"] == "waiting"
    engine.say("001-first", "Author", "Lead with the planted-effect check.", runs=tmp_path / "runs", root=tmp_path / "st")

    second = engine.run(backend="offline", literature="off", name="second", goal="Act on them",
                        continues="001-first", **kw)
    rd = tmp_path / "runs/002-second"
    assert (second["status"], second["exit_code"]) == ("proposing", 4)
    assert not (rd / "scan.json").exists()                               # no work was done before approval
    carried = json.loads((rd / "carry_forward.json").read_text())
    assert carried["proposes"][0]["kind"] == "instruction"
    assert {p["kind"] for p in carried["proposes"]} <= {"instruction", "lesson"}   # never a finding
    assert engine.carry("002-second", by="", **kw)["exit_code"] == 2      # a name is required

    out = engine.carry("002-second", by="A. Author", **kw)
    assert out["status"] == "waiting" and (rd / "scan.json").exists()
    assert [m["text"] for m in __import__("intelligence.dialogue", fromlist=["x"]).read(rd)] == \
           ["Lead with the planted-effect check."]                        # the instruction carried over
    assert any("inherited from 001-first" in n for n in json.loads((rd / "run_manifest.json").read_text())["notes"])
    hist = engine.history(root=tmp_path / "st")
    assert [r["id"] for r in hist["runs"]] == ["001-first", "002-second"]
    assert hist["runs"][0]["outcome"]["goal"] == "Find the weak points"


def test_dropping_an_item_stops_it_being_inherited(tmp_path, small):
    kw = dict(runs=tmp_path / "runs", root=tmp_path / "st")
    engine.run(backend="offline", literature="off", name="one", goal="g", **kw)
    engine.say("001-one", "Author", "Do not carry this.", runs=tmp_path / "runs", root=tmp_path / "st")
    engine.run(backend="offline", literature="off", name="two", goal="g2", continues="001-one", **kw)
    engine.carry("002-two", by="A. Author", drop=["001-one#1"], **kw)
    from intelligence import dialogue
    assert dialogue.read(tmp_path / "runs/002-two") == []                 # nothing was carried


def test_lessons_change_the_next_run(tmp_path):
    from intelligence import programme
    cfg = {"limits": {"literature_rounds": 3}, "models": {"fallback": {"openai": "gpt-6.2-sol", "gemini": "gemini-4-carbon"}}}
    items = [dict(kind="thin_topic", summary="Too few relevant papers on spatial nulls."),
             dict(kind="blocked_experiment", summary="R5 could not be run: needs a spillover model"),
             dict(kind="model_failure", summary="The framer step did not complete (timeout)."),
             dict(kind="model_failure", summary="The framer step did not complete (invalid structure).")]
    out, roles, notes = programme.apply_lessons(items, cfg, {"framer": "gemini-4-carbon", "critic": "gpt-6.2-sol"})
    assert out["limits"]["literature_rounds"] == 4
    assert out["blocked_experiments"] == ["R5"]
    assert roles["framer"] == "gpt-6.2-sol" and roles["critic"] == "gpt-6.2-sol"   # off the provider that failed twice
    assert any("failed twice" in n for n in notes) and len(notes) == 3    # every change is stated


def test_a_draft_run_needs_the_author_to_say_the_experiments_are_settled(tmp_path, small):
    kw = dict(runs=tmp_path / "runs", root=tmp_path / "st")
    blocked = engine.run(backend="offline", literature="off", name="draft", goal="Write it", phase="draft", **kw)
    assert blocked["exit_code"] == 2 and "satisfied" in blocked["blockers"][0]
    engine.satisfied("experiments", "A. Author", "R2 and R3 are done.", root=tmp_path / "st")
    ok = engine.run(backend="offline", literature="off", name="draft", goal="Write it", phase="draft", **kw)
    assert ok["status"] == "waiting"
