"""BioPaperStudio: Parallel Multi-Agent Biology Manuscript Orchestrator.

Enhances the publication/ PaperOrchestra pipeline specifically for Thesis-ccc and
PLOS Computational Biology WITHOUT modifying the pinned paper-orchestra/ checkout.

Workflow (7 waves, parallel where independent):
  Wave 1 - Understanding   : Build unified Project Mind Map (project_mind_map.{json,md,mmd}).
  Wave 2 - Architecture    : Journal-scoped OutlineAgent blueprint (PLOS Comp Biol).
  Wave 3 - Parallel Draft  : 4 specialist writers run SIMULTANEOUSLY via ThreadPoolExecutor:
                               IntroBioAgent | ResultsAgent | MethodsAgent | DiscussionAgent
  Wave 4 - Assembly        : Managing Editor writes Abstract + Author summary + Supporting info;
                             stitches into pinned PLOS template with restore_fixed().
  Wave 5 - Parallel Review : 4 editorial reviewers + deterministic anti_slop.py run SIMULTANEOUSLY:
                               StatisticalReviewer | BiologyReviewer | JournalScopeEditor | AntiSlopAuditor
  Wave 6 - Gated Revision  : Evidence-gated polish (fix_by='text' only). Accepted ONLY if:
                               (a) compiles cleanly, (b) no new untraceable numbers/citations,
                               (c) zero lost [PENDING] markers, (d) anti-slop score does not regress.
  Wave 7 - Overleaf Bundle : Compiles manuscript.tex + manuscript_plos.tex via local TinyTeX,
                             runs check_manuscript.py, and exports a validated Overleaf-ready .zip!

Usage:
  python run_bio_studio.py --config development --backend stub --execute   # free offline full test
  python run_bio_studio.py --config manuscript                             # preflight + cost estimate
  python run_bio_studio.py --config manuscript --execute --max-usd 6       # real Gemini run
  python run_bio_studio.py --mind-map-only                                 # rebuild mind map only
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import contextlib
import datetime as dt
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

import yaml

from anti_slop import audit_prose
from build_mind_map import write_mind_map
from check_manuscript import check as plos_check
from common import PO, PO_SHA, PUB, git, load_env, sha256
from package_overleaf import package_overleaf
from run_manuscript import (
    MeteredClient,
    SpendCapReached,
    Tee,
    compile_tex,
    estimate_tokens,
    guard,
    preflight,
    redact,
    restore_fixed,
)

sys.dont_write_bytecode = True
PROMPTS = PUB / "config" / "prompts"
BIO_AGENTS = PUB / "config" / "bio_agents"
JOURNALS = PUB / "config" / "journals"


# ------------------------------------------------------------------ thread-safe metering
class ThreadSafeMeteredClient(MeteredClient):
    """Thread-safe wrapper around MeteredClient for parallel multi-agent waves."""

    def __init__(self, inner, cfg, prices, cap, usage_path):
        super().__init__(inner, cfg, prices, cap, usage_path)
        self._lock = threading.Lock()

    def generate_content(self, model, contents, config, stage_override: str | None = None):
        if model not in self.prices:
            raise SpendCapReached(f"no price recorded for {model}; add it to config/prices.yaml")
        if getattr(config, "tools", None):
            raise SpendCapReached("tool use is disabled in this pipeline")
        config.max_output_tokens = self.cfg["max_output_tokens"]
        config.temperature = self.cfg["temperature"]
        est = estimate_tokens(contents) + estimate_tokens(getattr(config, "system_instruction", "") or "")
        worst = self.cost(model, est, self.cfg["max_output_tokens"])
        with self._lock:
            if self.spent + worst > self.cap:
                raise SpendCapReached(f"next call could cost ${worst:.3f}; spent ${self.spent:.3f} of ${self.cap:.2f}")
            self.spent += worst  # reserve conservatively while in flight
        stage_name = stage_override or self.stage
        t0, row = time.time(), dict(stage=stage_name, model=model, est_input=est)
        actual_usd = worst
        try:
            r = self.inner.models.generate_content(model=model, contents=contents, config=config)
            u = r.usage_metadata
            i = (u.prompt_token_count or 0)
            o = (u.candidates_token_count or 0) + (u.thoughts_token_count or 0)
            actual_usd = self.cost(model, i, o)
            row.update(ok=True, input=i, output=o, usd=actual_usd)
            return r
        except Exception as e:
            row.update(ok=False, input=est, output=0, usd=worst, error=redact(str(e))[:300])
            raise
        finally:
            row.update(seconds=round(time.time() - t0, 1), at=dt.datetime.now().isoformat(timespec="seconds"))
            with self._lock:
                self.spent += (actual_usd - worst)
                with open(self.path, "a", encoding="utf-8") as f:
                    f.write(json.dumps(row) + "\n")


# ------------------------------------------------------------------ helpers
def _extract_latex_block(text: str) -> str:
    m = re.search(r"```latex\s*(.*?)```", text, re.S)
    if m:
        return m.group(1).strip()
    m = re.search(r"```tex\s*(.*?)```", text, re.S)
    if m:
        return m.group(1).strip()
    return text.strip()


def _extract_json_block(text: str) -> dict:
    m = re.search(r"```json\s*(.*?)```", text, re.S)
    raw = m.group(1).strip() if m else text.strip()
    try:
        return json.loads(raw)
    except json.JSONDecodeError:
        s = raw.find("{")
        e = raw.rfind("}")
        if s != -1 and e > s:
            return json.loads(raw[s:e + 1])
        return {"issues": []}


def _replace_section(tex: str, sec_name: str, body: str) -> str:
    """Insert body directly beneath \\section*{sec_name} without disturbing layout or %%FIXED blocks."""
    header = f"\\section*{{{sec_name}}}"
    idx = tex.find(header)
    if idx == -1:
        raise ValueError(f"Section header '{header}' not found in template")
    start = idx + len(header)
    # Find the next structural boundary (never consume layout directives like \clearpage)
    boundaries = [
        tex.find(tok, start)
        for tok in ("\\clearpage", "\\section*{", "\\section{", "%%FIXED-START ", "\\bibliography{", "\\end{document}")
    ]
    boundaries = [b for b in boundaries if b != -1]
    end = min(boundaries) if boundaries else len(tex)
    return tex[:start] + "\n" + body.strip() + "\n\n" + tex[end:]


def _bio_prompt(agent_name: str) -> str:
    common = (PROMPTS / "common.md").read_text(encoding="utf-8")
    style = (PROMPTS / "bio_style_guide.md").read_text(encoding="utf-8")
    role = (BIO_AGENTS / f"{agent_name}.md").read_text(encoding="utf-8")
    return f"{common}\n\n{style}\n\n{role}"


def estimate_bio_cost(cfg: dict, prices: dict, mind_map_chars: int = 8000) -> tuple[list, float, float]:
    mat = PUB / cfg["materials_dir"]
    sz = lambda p: estimate_tokens(p.read_text(encoding="utf-8")) if p.exists() else 0
    base = sz(mat / "idea_sparse.md") + sz(mat / "experimental_log.md") + (mind_map_chars // 3)
    refs = sz(PUB / cfg["reference_details"])
    draft = 14000
    cap = cfg["max_output_tokens"]
    calls = [
        ("outline", base + 2000, 4000, cfg["writer_model"]),
        ("write_intro", base + refs + 1500, 3500, cfg["writer_model"]),
        ("write_results", base + 2000, 7000, cfg["writer_model"]),
        ("write_methods", base + 1500, 5000, cfg["writer_model"]),
        ("write_discussion", base + refs + 1500, 4500, cfg["writer_model"]),
        ("editor_frontmatter", draft + 2000, 2000, cfg["writer_model"]),
    ]
    for r in range(1, cfg["refinement_rounds"] + 1):
        calls += [
            (f"review_stats_r{r}", base + draft, 2500, cfg["critic_model"]),
            (f"review_biology_r{r}", base + refs + draft, 2500, cfg["critic_model"]),
            (f"review_scope_r{r}", draft + 2000, 2000, cfg["critic_model"]),
            (f"review_antislop_r{r}", draft + 2000, 2500, cfg["critic_model"]),
            (f"revise_r{r}", base + refs + draft + 4000, 18000, cfg["writer_model"]),
        ]
    dummy = MeteredClient(None, cfg, prices, 0, PUB / "does-not-exist")
    exp = sum(dummy.cost(m, i, min(o, cap)) for _, i, o, m in calls)
    worst = sum(dummy.cost(m, i, cap) for _, i, _, m in calls)
    return calls, exp, worst


# ------------------------------------------------------------------ main orchestration
def run_studio(cfg: dict, a: argparse.Namespace, rd: Path, journal: dict) -> dict:
    sys.path.insert(0, str(PO))
    from types import SimpleNamespace as NS

    prices = yaml.safe_load(open(PUB / "config/prices.yaml", encoding="utf-8"))
    cap = min(x for x in (a.max_usd, cfg["spend_cap_usd"] or None) if x is not None) if a.backend == "gemini" else 1e9

    if a.backend == "gemini":
        from google import genai
        from google.genai import types
        inner = genai.Client(api_key=os.environ["GEMINI_API_KEY"])
        make_cfg = lambda sys_inst: types.GenerateContentConfig(system_instruction=sys_inst)
    else:
        sys.path.insert(0, str(PUB / "tests"))
        from stub_bio_backend import StubBioClient
        inner = StubBioClient()
        make_cfg = lambda sys_inst: NS(system_instruction=sys_inst, tools=None, max_output_tokens=None, temperature=None)

    meter = ThreadSafeMeteredClient(inner, cfg, prices, cap, rd / "usage.jsonl")

    inp = rd / "inputs"
    ms = rd / "manuscript"
    ms.mkdir(exist_ok=True)
    shutil.copytree(inp / "figures", ms / "figures", dirs_exist_ok=True)
    for f in ("references.bib", "plos2025.bst"):
        shutil.copy2(inp / f, ms / f)

    template = (inp / "template.tex").read_text(encoding="utf-8")
    idea_text = (inp / "idea_sparse.md").read_text(encoding="utf-8")
    log_text = (inp / "experimental_log.md").read_text(encoding="utf-8")
    mind_map_md = (inp / "project_mind_map.md").read_text(encoding="utf-8")
    guidelines = (inp / "guidelines.md").read_text(encoding="utf-8")
    refs = json.loads((inp / "reference_details.json").read_text(encoding="utf-8"))
    keys = set(refs)
    evidence = log_text + "\n" + idea_text + "\n" + template
    ref_library = json.dumps({k: {"title": r["title"], "abstract": r.get("abstract", "")} for k, r in refs.items()}, ensure_ascii=False)
    fig_info = (inp / "figures" / "info.json").read_text(encoding="utf-8")
    journal_yaml = json.dumps(journal, indent=1, ensure_ascii=False)

    def call_llm(stage: str, model: str, sys_inst: str, prompt_text: str) -> str:
        t0 = time.time()
        resp = meter.generate_content(model=model, contents=prompt_text, config=make_cfg(sys_inst), stage_override=stage)
        print(f"  [{stage}] done in {time.time() - t0:.2f}s ({model})")
        return resp.text

    # ---- Wave 2: Architecture Blueprint ----
    print("\n=== Wave 2: Journal-Scoped Blueprint ===")
    outline_sys = (PROMPTS / "common.md").read_text(encoding="utf-8") + "\n" + (PROMPTS / "outline.md").read_text(encoding="utf-8")
    outline_prompt = (
        f"--- project_mind_map.md ---\n{mind_map_md}\n"
        f"--- idea_sparse.md ---\n{idea_text}\n"
        f"--- experimental_log.md ---\n{log_text}\n"
        f"--- journal_profile ---\n{journal_yaml}\n"
        f"--- figures ---\n{fig_info}\n"
        "Task: plan the manuscript. Return one JSON object."
    )
    outline_raw = call_llm("outline", cfg["writer_model"], outline_sys, outline_prompt)
    outline = _extract_json_block(outline_raw)
    (rd / "outline.json").write_text(json.dumps(outline, indent=2, ensure_ascii=False), encoding="utf-8")
    outline_txt = json.dumps(outline, indent=1, ensure_ascii=False)

    # ---- Wave 3: 4 Parallel Specialist Writers ----
    print("\n=== Wave 3: Parallel Specialist Writers (4 agents simultaneous) ===")
    t_w3 = time.time()
    shared_ctx = (
        f"--- project_mind_map.md ---\n{mind_map_md}\n"
        f"--- outline.json ---\n{outline_txt}\n"
        f"--- experimental_log.md ---\n{log_text}\n"
        f"--- figures ---\n{fig_info}\n"
        f"--- guidelines ---\n{guidelines}\n"
        f"--- verified_reference_library ---\n{ref_library}\n"
    )
    writer_specs = [
        ("write_intro", "intro_bio", "Introduction"),
        ("write_results", "results_bio", "Results"),
        ("write_methods", "methods_bio", "Materials and methods"),
        ("write_discussion", "discussion_bio", "Discussion"),
    ]
    draft_sections: dict[str, str] = {}
    with cf.ThreadPoolExecutor(max_workers=4) as ex:
        futs = {
            ex.submit(call_llm, stg, cfg["writer_model"], _bio_prompt(ag), shared_ctx): (stg, sec)
            for stg, ag, sec in writer_specs
        }
        for fut in cf.as_completed(futs):
            stg, sec = futs[fut]
            draft_sections[sec] = _extract_latex_block(fut.result())
    print(f"  Wave 3 wall-clock time (4 parallel writers): {time.time() - t_w3:.2f}s")
    (rd / "sections_raw.json").write_text(json.dumps(draft_sections, indent=2, ensure_ascii=False), encoding="utf-8")

    # ---- Wave 4: Managing Editor Front Matter + Assembly ----
    print("\n=== Wave 4: Front Matter Synthesis & Template Assembly ===")
    fm_prompt = (
        f"--- project_mind_map.md ---\n{mind_map_md}\n"
        f"--- finalized_sections ---\n{json.dumps(draft_sections, ensure_ascii=False)}\n"
        f"--- experimental_log.md ---\n{log_text}\n"
        f"--- guidelines ---\n{guidelines}\n"
        "Return JSON with abstract, author_summary, supporting_information."
    )
    fm = _extract_json_block(call_llm("editor_frontmatter", cfg["writer_model"], _bio_prompt("editor_frontmatter"), fm_prompt))

    cur = template
    cur = _replace_section(cur, "Abstract", fm.get("abstract", ""))
    cur = _replace_section(cur, "Author summary", fm.get("author_summary", ""))
    for sec in ("Introduction", "Results", "Discussion", "Materials and methods"):
        cur = _replace_section(cur, sec, draft_sections[sec])
    cur = _replace_section(cur, "Supporting information", fm.get("supporting_information", "[PENDING VALIDATION: supporting information list]"))
    cur = restore_fixed(cur, template)
    (rd / "draft.tex").write_text(cur, encoding="utf-8")

    # ---- Wave 5 & 6: Parallel 4-Reviewer Editorial Panel + Evidence-Gated Revision ----
    worklog = []
    for rnd in range(1, cfg["refinement_rounds"] + 1):
        print(f"\n=== Wave 5 (Round {rnd}): Parallel Editorial Panel (4 reviewers + deterministic anti-slop) ===")
        t_w5 = time.time()
        slop_res = audit_prose(cur)
        det_guard = guard(cur, evidence, keys)
        (rd / f"anti_slop_r{rnd}.json").write_text(json.dumps(slop_res, indent=2), encoding="utf-8")
        print(f"  [deterministic anti-slop] score={slop_res['human_scientific_score']}/100, cliches={slop_res['n_cliche_hits']}, templates={slop_res['n_template_hits']}")
        print(f"  [deterministic guard]     {det_guard or 'clean'}")

        rev_ctx = (
            f"--- project_mind_map.md ---\n{mind_map_md}\n"
            f"--- experimental_log.md ---\n{log_text}\n"
            f"--- journal_profile ---\n{journal_yaml}\n"
            f"--- anti_slop_deterministic_report ---\n{json.dumps(slop_res, ensure_ascii=False)}\n"
            f"--- verified_reference_library ---\n{ref_library}\n"
            f"--- manuscript ---\n{cur}\n"
        )
        reviewer_agents = [
            (f"review_stats_r{rnd}", "reviewer_stats"),
            (f"review_biology_r{rnd}", "reviewer_biology"),
            (f"review_scope_r{rnd}", "reviewer_scope"),
            (f"review_antislop_r{rnd}", "reviewer_antislop"),
        ]
        all_issues: list[dict] = []
        panel_reports: dict[str, dict] = {}
        with cf.ThreadPoolExecutor(max_workers=4) as ex:
            futs = {
                ex.submit(call_llm, stg, cfg["critic_model"], _bio_prompt(ag), rev_ctx): (stg, ag)
                for stg, ag in reviewer_agents
            }
            for fut in cf.as_completed(futs):
                stg, ag = futs[fut]
                parsed = _extract_json_block(fut.result())
                panel_reports[ag] = parsed
                for iss in parsed.get("issues", []):
                    iss.setdefault("source_reviewer", ag)
                    all_issues.append(iss)
        print(f"  Wave 5 wall-clock time (4 parallel reviewers): {time.time() - t_w5:.2f}s | issues={len(all_issues)}")
        (rd / f"panel_round{rnd}.json").write_text(json.dumps(panel_reports, indent=2, ensure_ascii=False), encoding="utf-8")

        text_fixes = [x for x in all_issues if x.get("fix_by") == "text"]
        for p in det_guard:
            text_fixes.append({"severity": "high", "location": "manuscript", "problem": p, "fix_by": "text", "suggestion": "remove or correct verbatim from evidence"})
        for s_iss in slop_res.get("issues", []):
            if s_iss["severity"] in ("high", "medium"):
                text_fixes.append({"severity": s_iss["severity"], "location": "prose", "problem": f"{s_iss['type']}: {s_iss['match']}", "fix_by": "text", "suggestion": s_iss["suggestion"]})

        if not text_fixes:
            worklog.append({"round": rnd, "accepted": False, "reason": "no text fixes needed", "anti_slop_score": slop_res["human_scientific_score"]})
            break

        print(f"=== Wave 6 (Round {rnd}): Evidence-Gated Revision ({len(text_fixes)} text fixes) ===")
        revise_sys = _bio_prompt("editor_frontmatter").split("You are the")[0] + "\n" + (PROMPTS / "revise.md").read_text(encoding="utf-8") + "\n" + (PROMPTS / "bio_style_guide.md").read_text(encoding="utf-8")
        revise_prompt = (
            f"--- consolidated_editorial_fixes ---\n{json.dumps(text_fixes, ensure_ascii=False)}\n"
            f"--- experimental_log.md ---\n{log_text}\n"
            f"--- verified_reference_library ---\n{ref_library}\n"
            f"--- manuscript ---\n{cur}\n"
        )
        revised_raw = _extract_latex_block(call_llm(f"revise_r{rnd}", cfg["writer_model"], revise_sys, revise_prompt))
        (rd / f"revision{rnd}.tex").write_text(revised_raw, encoding="utf-8")

        try:
            cand = restore_fixed(revised_raw, template)
            (ms / "candidate.tex").write_text(cand, encoding="utf-8")
            built, _ = compile_tex(ms, "candidate")
            probs = guard(cand, evidence, keys)
            worse = set(probs) - set(det_guard)
            lost_pending = cand.count("[PENDING") < cur.count("[PENDING")
            slop_new = audit_prose(cand)
            slop_regressed = slop_new["human_scientific_score"] < slop_res["human_scientific_score"] - 2
            ok = built and not worse and not lost_pending and not slop_regressed
            why = [] if ok else (
                (["does not compile"] if not built else [])
                + sorted(worse)
                + (["removed a PENDING marker"] if lost_pending else [])
                + ([f"anti-slop regressed {slop_res['human_scientific_score']} -> {slop_new['human_scientific_score']}"] if slop_regressed else [])
            )
        except ValueError as e:
            ok, probs, why, slop_new = False, [], [str(e)], slop_res

        worklog.append({
            "round": rnd,
            "accepted": ok,
            "rejected_because": why,
            "anti_slop_before": slop_res["human_scientific_score"],
            "anti_slop_after": slop_new["human_scientific_score"],
            "guard_problems": probs,
        })
        print(f"  [gate] round {rnd}: {'ACCEPTED' if ok else f'REJECTED: {why}'} "
              f"(anti-slop {slop_res['human_scientific_score']} -> {slop_new['human_scientific_score']})")
        if ok:
            cur = cand
        for f in ms.glob("candidate.*"):
            f.unlink()

    # ---- Wave 7: Final Compile, Audit & Overleaf ZIP Packaging ----
    print("\n=== Wave 7: Compilation, PLOS Audit & Overleaf ZIP Package ===")
    (ms / "manuscript.tex").write_text(cur, encoding="utf-8")
    (ms / "manuscript_plos.tex").write_text(re.sub(r"\\includegraphics(\[[^\]]*\])?\{[^}]*\}", "", cur), encoding="utf-8")
    latex_status = {}
    for stem in ("manuscript", "manuscript_plos"):
        ok, errs = compile_tex(ms, stem)
        latex_status[stem] = {"built": ok, "messages": sorted(set(errs))}
        print(f"  [latex] {stem}: {'built' if ok else 'FAILED'} | msgs: {sorted(set(errs)) or 'none'}")

    final_slop = audit_prose(cur)
    F, O = plos_check(cur, evidence, keys, ms)
    report = {
        "run_id": rd.name,
        "backend": a.backend,
        "journal": journal.get("id", "plos_comp_biol"),
        "spent_usd": round(meter.spent, 6),
        "n_calls": sum(1 for _ in open(rd / "usage.jsonl", encoding="utf-8")) if (rd / "usage.jsonl").exists() else 0,
        "anti_slop": final_slop,
        "latex": latex_status,
        "check_failures": F,
        "check_open": O,
        "worklog": worklog,
    }
    (rd / "quality_report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    (rd / "worklog.json").write_text(json.dumps(worklog, indent=2, ensure_ascii=False), encoding="utf-8")

    pkg = package_overleaf(rd)
    print(f"  [overleaf] {pkg['zip_path']} ({pkg['size_bytes']:,} bytes, valid={pkg['valid']}, figs={pkg['n_figures_included']})")
    print(f"  [anti-slop final] score={final_slop['human_scientific_score']}/100, cliches={final_slop['n_cliche_hits']}")
    print(f"  [check] {len(F)} failures, {len(O)} open items")
    print(f"  [usage] ${meter.spent:.4f} over {report['n_calls']} calls (cap ${cap:g})")
    return {"report": report, "overleaf_zip": pkg}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", choices=["development", "manuscript"], default="manuscript")
    ap.add_argument("--journal", default="plos_comp_biol")
    ap.add_argument("--backend", default="gemini", choices=["gemini", "stub"])
    ap.add_argument("--execute", action="store_true", help="without this, only mind map + preflight + cost estimate run")
    ap.add_argument("--mind-map-only", action="store_true")
    ap.add_argument("--max-usd", type=float)
    ap.add_argument("--run-id")
    a = ap.parse_args()

    load_env()
    mm = write_mind_map(journal_id=a.journal)
    print(f"[mind map] {mm['stats']['n_workstreams']} workstreams | {mm['stats']['n_main_claims']} main claims | "
          f"{mm['stats']['n_excluded_claims']} excluded (isolated) | {mm['stats']['n_main_figures']} figures")
    if a.mind_map_only:
        return 0

    cfg = yaml.safe_load(open(PUB / f"config/{a.config}.yaml", encoding="utf-8"))
    journal = yaml.safe_load(open(JOURNALS / f"{a.journal}.yaml", encoding="utf-8"))
    prices = yaml.safe_load(open(PUB / "config/prices.yaml", encoding="utf-8"))
    calls, exp, worst = estimate_bio_cost(cfg, prices, len((PUB / "evidence/project_mind_map.md").read_text(encoding="utf-8")))
    print(f"BioPaperStudio mode={cfg['mode']} journal={journal['name']} writer={cfg['writer_model']} critic={cfg['critic_model']} calls={len(calls)}")
    print(f"estimated cost: expected ${exp:.2f}, ceiling without retries ${worst:.2f}")

    fail, note = preflight(cfg, a)
    print("\n".join(["note: " + n for n in note] + ["BLOCKED: " + f for f in fail]) or "preflight: clear")
    if not a.execute:
        return 0
    if fail:
        print("Not started.")
        return 2

    rid = a.run_id or f"bio_{'smoke' if a.config == 'development' else 'v001'}/{dt.datetime.now():%Y%m%d-%H%M%S}-{a.backend}"
    rd = PUB / "runs" / rid
    if rd.exists():
        sys.exit(f"{rd} exists; previous runs are never overwritten")

    mat = PUB / cfg["materials_dir"]
    src = {f: mat / f for f in ("idea_sparse.md", "experimental_log.md")}
    src |= {f"figures/{p.name}": p for p in (mat / "figures").iterdir()}
    src |= {p.name: p for p in (PUB / "templates/plos").iterdir()}
    src |= {
        "reference_details.json": PUB / cfg["reference_details"],
        "references.bib": mat / "references.bib" if cfg["mode"] == "development" else PUB / "literature/verified_references.bib",
        "project_mind_map.md": PUB / "evidence/project_mind_map.md",
        "project_mind_map.json": PUB / "evidence/project_mind_map.json",
    }
    for k, p in src.items():
        (rd / "inputs" / k).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, rd / "inputs" / k)

    man = rd / "run_manifest.json"
    man.write_text(json.dumps({
        "run_id": rid,
        "engine": "BioPaperStudio-v1",
        "journal": a.journal,
        "backend": a.backend,
        "started": dt.datetime.now().isoformat(timespec="seconds"),
        "thesis_commit": git("rev-parse", "HEAD"),
        "paper_orchestra": PO_SHA,
        "max_usd": a.max_usd,
        "config": cfg,
        "inputs_sha256": {k: sha256(p.read_bytes()) for k, p in src.items()},
    }, indent=2), encoding="utf-8")

    status = "failed"
    with contextlib.redirect_stdout(Tee(rd / "run.log")):
        try:
            res = run_studio(cfg, a, rd, journal)
            status = "complete" if res["overleaf_zip"]["valid"] else "incomplete_package"
        except SpendCapReached as e:
            status = f"stopped: {e}"
        except Exception as e:
            import traceback
            print(traceback.format_exc())
            status = f"failed: {type(e).__name__}: {e}"
        print("run status:", status)

    m = json.loads(man.read_text(encoding="utf-8"))
    m.update(status=redact(status), finished=dt.datetime.now().isoformat(timespec="seconds"))
    man.write_text(json.dumps(m, indent=2), encoding="utf-8")
    print("output:", rd)
    return 0 if status == "complete" else 1


if __name__ == "__main__":
    sys.exit(main())
