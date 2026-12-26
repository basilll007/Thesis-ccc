"""Bounded, metered driver for the PaperOrchestra agents, adapted to PLOS Computational Biology.

  python run_manuscript.py --config development                      # preflight + cost estimate only
  python run_manuscript.py --config development --backend stub --execute   # offline plumbing test
  python run_manuscript.py --config development --execute --max-usd 0.25   # paid synthetic smoke test
  python run_manuscript.py --config manuscript  --execute --max-usd N      # real run
  add --run-id ID --resume to continue an interrupted run with unchanged inputs

What differs from upstream paper_writing_cli.py, and why, is in audit/paper_orchestra_adaptations.md.
"""
import argparse, contextlib, csv, datetime as dt, io, json, os, re, shutil, subprocess, sys, time
import yaml
from common import PO, PO_SHA, PUB, git, load_env, sha256, tex_bin, tex_cmd, untraced

sys.dont_write_bytecode = True
PROMPTS = PUB / "config/prompts"
SECRET = re.compile(r"AIza[0-9A-Za-z_\-]{20,}|AQ\.[0-9A-Za-z_\-]{20,}|sk-[0-9A-Za-z_\-]{20,}")


class SpendCapReached(BaseException):
    """BaseException on purpose: upstream retry loops catch Exception and would retry through the cap."""


def redact(s):
    for k in ("GEMINI_API_KEY", "GOOGLE_API_KEY", "SEMANTIC_SCHOLAR_API_KEY", "OPENAI_API_KEY"):
        if len(os.environ.get(k, "")) > 7:
            s = s.replace(os.environ[k], "[REDACTED]")
    return SECRET.sub("[REDACTED]", s)


class Tee(io.TextIOBase):
    def __init__(self, path):
        self.f, self.out = open(path, "a", encoding="utf-8"), sys.stdout

    def write(self, s):
        s = redact(s)
        self.f.write(s); self.f.flush(); self.out.write(s)
        return len(s)

    def flush(self):
        self.out.flush()


# ------------------------------------------------------------------ metering
class MeteredClient:
    """Wraps a genai client: enforces the token cap and spend cap, records usage for every attempt."""

    def __init__(self, inner, cfg, prices, cap, usage_path):
        self.inner, self.cfg, self.prices, self.cap, self.path = inner, cfg, prices, cap, usage_path
        self.models, self.stage = self, "setup"
        # A row written while an interrupt unwound the call has no cost recorded. Reading it as zero keeps the
        # run resumable; the alternative is an unhandled KeyError that can only be cleared by hand-editing the log.
        self.spent = sum(r.get("usd", 0.0) for r in map(json.loads, open(usage_path))) if usage_path.exists() else 0.0

    def cost(self, model, i, o):
        p = self.prices[model]
        big = i > 200_000 and "input_over_200k" in p
        return (i * p["input_over_200k" if big else "input"] + o * p["output_over_200k" if big else "output"]) / 1e6

    def generate_content(self, model, contents, config):
        if model not in self.prices:
            raise SpendCapReached(f"no price recorded for {model}; add it to config/prices.yaml")
        if getattr(config, "tools", None):
            raise SpendCapReached("tool use (for example search grounding) is disabled in this pipeline")
        config.max_output_tokens = self.cfg["max_output_tokens"]
        config.temperature = self.cfg["temperature"]
        est = estimate_tokens(contents) + estimate_tokens(config.system_instruction or "")
        worst = self.cost(model, est, self.cfg["max_output_tokens"])
        if self.spent + worst > self.cap:
            raise SpendCapReached(f"next call could cost ${worst:.3f}; spent ${self.spent:.3f} of ${self.cap:.2f}")
        t0, row = time.time(), dict(stage=self.stage, model=model, est_input=est)
        try:
            r = self.inner.models.generate_content(model=model, contents=contents, config=config)
            u = r.usage_metadata
            i, o = u.prompt_token_count or 0, (u.candidates_token_count or 0) + (u.thoughts_token_count or 0)
            row.update(ok=True, input=i, output=o, usd=self.cost(model, i, o))
            return r
        except Exception as e:
            # Billing of a failed request is unknown, so charge the worst case against the cap.
            row.update(ok=False, input=est, output=0, usd=worst, error=redact(str(e))[:300])
            raise
        finally:
            row.update(seconds=round(time.time() - t0, 1), at=dt.datetime.now().isoformat(timespec="seconds"))
            self.spent += row.get("usd", worst)
            with open(self.path, "a", encoding="utf-8") as f:
                f.write(json.dumps(row) + "\n")


def estimate_tokens(x):
    if isinstance(x, str):
        return len(x) // 3 + 1  # conservative for English and LaTeX
    if isinstance(x, (list, tuple)):
        return sum(map(estimate_tokens, x))
    if getattr(x, "parts", None):
        return estimate_tokens(x.parts)
    if getattr(x, "text", None):
        return estimate_tokens(x.text)
    return 2500  # one image part


# ------------------------------------------------------------------ preflight
def preflight(cfg, a):
    fail, note = [], []
    if git("-C", str(PO), "rev-parse", "HEAD") != PO_SHA:
        fail.append("paper-orchestra checkout is not at the pinned commit")
    if git("-C", str(PO), "status", "--porcelain"):
        fail.append("paper-orchestra checkout has local changes")
    if not tex_cmd("pdflatex"):
        fail.append("pdflatex not found: install the project-local TeX (see SETUP.md) or put one on PATH")
    if subprocess.run(["git", "-C", str(PUB), "check-ignore", "-q", str(PUB / ".env")]).returncode:
        fail.append("publication/.env is not git-ignored")
    if cfg["use_plotting"]:
        fail.append("use_plotting must stay false: figures come only from deterministic scripts")
    mat = PUB / cfg["materials_dir"]
    for f in ("idea_sparse.md", "experimental_log.md", "figures/info.json"):
        if not (mat / f).exists():
            fail.append(f"missing input {mat / f}")
    real = cfg["mode"] == "manuscript"
    if real:
        import validate_evidence as ve
        fail += ["evidence: " + p for p in ve.problems()]
        ref = list(csv.DictReader(open(PUB / "evidence/reference_registry.csv", encoding="utf-8")))
        fail += [f'reference {r["key"]} is {r["status"]}' for r in ref if r["status"] != "VERIFIED"]
        if ve.unapproved():
            fail.append("claims without author approval: " + ", ".join(ve.unapproved()))
        note += [f"open placeholder in {f}: {m}" for f, m in ve.placeholders()]
    elif "TEST MATERIALS" not in (mat / "idea_sparse.md").read_text(encoding="utf-8"):
        fail.append("development mode accepts only fixtures labelled TEST MATERIALS")
    if a.backend == "gemini":
        if not os.environ.get("GEMINI_API_KEY"):
            fail.append("GEMINI_API_KEY is not set (put it in publication/.env)")
        if os.environ.get("VERTEX_AI_PROJECT"):
            fail.append("VERTEX_AI_PROJECT is set and upstream would prefer it; unset it")
        if real and os.environ.get("GEMINI_PAID_TIER_CONFIRMED", "").lower() != "yes":
            fail.append("paid tier not confirmed (GEMINI_PAID_TIER_CONFIRMED)")
        if real and os.environ.get("MATERIALS_DISCLOSURE_AUTHORISED", "").lower() != "yes":
            fail.append("disclosure of unpublished material not authorised (MATERIALS_DISCLOSURE_AUTHORISED)")
        if a.execute and a.max_usd is None:
            fail.append("--max-usd is required for a paid run")
    elif real:
        fail.append("the stub backend is for synthetic tests only")
    return fail, note


def estimate(cfg, prices):
    mat = PUB / cfg["materials_dir"]
    size = lambda p: estimate_tokens(p.read_text(encoding="utf-8"))
    base = size(mat / "idea_sparse.md") + size(mat / "experimental_log.md")
    tpl = size(PUB / "templates/plos/template.tex") + size(PUB / "templates/plos/guidelines.md") + 1500
    refs = size(PUB / cfg["reference_details"])
    figs = 2500 * len(json.loads((mat / "figures/info.json").read_text(encoding="utf-8"))) if cfg["send_figures"] else 0
    draft, cap = 15000, cfg["max_output_tokens"]
    calls = [("outline", base + tpl, 6000), ("introduction", base + tpl + refs + 6000, 8000),
             ("sections", base + tpl + refs + figs + 6000, 25000)]
    for r in range(1, cfg["refinement_rounds"] + 1):
        calls += [(f"critique{r}", base + tpl + refs + draft, 8000), (f"revise{r}", base + tpl + refs + draft + 3000, 25000)]
    c = MeteredClient(None, cfg, prices, 0, PUB / "does-not-exist")
    price = lambda n, i, o: c.cost(cfg["critic_model" if n.startswith("crit") else "writer_model"], i, min(o, cap))
    expected = sum(price(*x) for x in calls)
    worst = sum(price(n, i, cap) for n, i, _ in calls)
    return calls, expected, worst


# ------------------------------------------------------------------ LaTeX helpers
BLOCK = re.compile(r"(?s)%%FIXED-START (\w+)\n.*?%%FIXED-END \1")


def restore_fixed(tex, template):
    """Put back the preamble, title/author front matter and author-owned blocks, whatever the model did."""
    tpl = {m[1]: m[0] for m in BLOCK.finditer(template)}
    if "\\begin{document}" not in tex or "\\end{flushleft}" not in tex:
        raise ValueError("model output is not a complete manuscript")
    head = template.split("\\end{flushleft}", 1)[0]
    body = tex.split("\\end{flushleft}", 1)[1].split("\\end{document}")[0]
    body = BLOCK.sub(lambda m: f"@@{m[1]}@@" if m[1] in tpl else "", body)      # intact blocks become tokens
    body = re.sub(r"(?m)^%%FIXED-(?:START|END) \w+\n?", "", body)               # stray markers go
    si = "\\section*{Supporting information}"
    if "@@declarations@@" not in body:
        if si not in body:
            raise ValueError("model output lacks the Supporting information section")
        before, after = body.split(si, 1)
        before = re.split(r"\\subsection\*?\{Ethics statement\}", before)[0].rstrip()  # drop an unmarked copy
        body = f"{before}\n\n@@declarations@@\n\n{si}{after}"
    if "@@ending@@" not in body:
        body = re.split(r"\\section\*?\{Acknowledg|\\nolinenumbers|\\bibliography\{", body)[0].rstrip() + "\n\n@@ending@@"
    for name in ("declarations", "ending"):
        if body.count(f"@@{name}@@") != 1:
            raise ValueError(f"protected block repeated: {name}")
        body = body.replace(f"@@{name}@@", tpl[name])
    return head + "\\end{flushleft}" + body.rstrip() + "\n\n\\end{document}\n"


def cites(tex):
    return {k.strip() for m in re.findall(r"\\cite\{([^}]*)\}", tex) for k in m.split(",") if k.strip()}


def guard(tex, evidence, keys):
    """Reasons to reject a draft or revision."""
    p = [f"unknown citation {k}" for k in sorted(cites(tex) - keys)]
    return p + [f"number not in evidence: {n:g}" for n in untraced(tex, evidence)]


def compile_tex(folder, stem):
    path = os.environ.get("PATH", "")
    if tex_bin():
        path = str(tex_bin()) + os.pathsep + path
    env = dict(os.environ, PATH=path, openin_any="p", openout_any="p")
    run = lambda exe, *c: subprocess.run([tex_cmd(exe), *c], cwd=folder, env=env, capture_output=True, timeout=180)
    pdf = folder / f"{stem}.pdf"
    pdf.unlink(missing_ok=True)
    cmd = ("pdflatex", "-no-shell-escape", "-interaction=nonstopmode", f"{stem}.tex")
    run(*cmd); run("bibtex", stem); run(*cmd); run(*cmd)
    log = (folder / f"{stem}.log").read_text(encoding="latin-1") if (folder / f"{stem}.log").exists() else ""
    return pdf.exists(), re.findall(r"(?m)^! .*|Citation `[^']+' .*undefined|Reference `[^']+' .*undefined", log)


# ------------------------------------------------------------------ pipeline
def run(cfg, a, rd):
    sys.path.insert(0, str(PO))
    os.chdir(rd)
    from google.genai import types
    import utils.gemini_utils as gu
    import methods.agents.outline_agent as oa
    import methods.agents.literature_review_agent as la
    import methods.agents.section_writing_agent as sa

    prices = yaml.safe_load(open(PUB / "config/prices.yaml"))
    cap = min(x for x in (a.max_usd, cfg["spend_cap_usd"] or None) if x is not None) if a.backend == "gemini" else 1e9
    if a.backend == "gemini":
        from google import genai
        inner = genai.Client(api_key=os.environ["GEMINI_API_KEY"])
    else:
        sys.path.insert(0, str(PUB / "tests"))
        from stub_backend import StubClient
        inner = StubClient()
    meter = MeteredClient(inner, cfg, prices, cap, rd / "usage.jsonl")
    gu._genai_client = meter

    # Upstream defaults to 5 attempts per call; bound it from the config.
    base_call = gu.call_gemini_with_contents
    def bounded(*x, **k):
        k["max_retries"] = cfg["max_attempts_per_call"]
        return base_call(*x, **k)
    gu.call_gemini_with_contents = oa.call_gemini_with_contents = la.call_gemini_with_contents = bounded

    common = (PROMPTS / "common.md").read_text(encoding="utf-8")
    prompt = lambda n: common + "\n" + (PROMPTS / f"{n}.md").read_text(encoding="utf-8")
    esc = lambda s: s.replace("{", "{{").replace("}", "}}")  # upstream calls .format() on these two
    oa.outline_agent_system_prompt = esc(prompt("outline"))
    la.literature_review_agent_writter_prompt = esc(prompt("introduction"))
    sa.section_writing_agent_prompt = prompt("sections")

    inp, ms = rd / "inputs", rd / "manuscript"
    log_text = (inp / "experimental_log.md").read_text(encoding="utf-8")
    evidence = log_text + (inp / "idea_sparse.md").read_text(encoding="utf-8") + (inp / "template.tex").read_text(encoding="utf-8")
    template = (inp / "template.tex").read_text(encoding="utf-8")
    refs = json.loads((inp / "reference_details.json").read_text(encoding="utf-8"))
    keys = set(refs)
    state = json.loads((rd / "stages.json").read_text()) if (rd / "stages.json").exists() else {}

    def stage(name, out, fn):
        if a.resume and state.get(name) and out.exists() and sha256(out.read_bytes()) == state[name]:
            print(f"[{name}] unchanged, skipped")
            return
        print(f"[{name}] running")
        meter.stage = name
        fn()
        state[name] = sha256(out.read_bytes())
        (rd / "stages.json").write_text(json.dumps(state, indent=1))

    class CuratedLiterature(la.HybridLiteratureAgent):
        """Uses only references already verified against Crossref/Europe PMC; no web search."""
        def _collect_search_tasks(self, outline):
            return []

        def _execute_tasks_in_parallel(self, tasks, outline, registry, processed, cutoff):
            fields = la.PaperData.model_fields
            for k, r in refs.items():
                d = dict(citation_key=k, title=r["title"], authors=r["authors"].split("; "), year=int(r["year"]),
                         venue=r["venue"], journal=r["venue"], volume=r["volume"], pages=r["pages"],
                         abstract=r["abstract"] or f'[No abstract available. Verified use: {r["supports"]}]',
                         found_in_section="Introduction")
                for n, f in fields.items():
                    if n not in d and f.is_required():
                        d[n] = "" if f.annotation is str else 0 if f.annotation in (int, float) else [] if "ist" in str(f.annotation) else None
                registry[k] = la.PaperData(**{n: v for n, v in d.items() if n in fields})

        def _generate_bibtex(self, papers):
            return (inp / "references.bib").read_text(encoding="utf-8")

    outline, lit = rd / "outline.json", rd / "literature"
    stage("outline", outline, lambda: oa.OutlineAgent(cfg["writer_model"], a.cutoff).run(
        str(inp / "idea_sparse.md"), str(inp / "experimental_log.md"), str(inp / "template.tex"),
        str(inp / "guidelines.md"), str(outline)))
    stage("introduction", lit / "updated_template.tex", lambda: CuratedLiterature(
        str(inp / "idea_sparse.md"), str(inp / "experimental_log.md"), str(inp / "template.tex"),
        str(inp / "guidelines.md"), str(lit), cfg["writer_model"], 1).run(str(outline), a.cutoff))

    def write_sections():
        intro = restore_fixed((lit / "updated_template.tex").read_text(encoding="utf-8"), template)
        (rd / "with_introduction.tex").write_text(intro, encoding="utf-8")
        shown = rd / "figures_for_model"
        shutil.copytree(inp / "figures", shown, dirs_exist_ok=True)
        if not cfg["send_figures"]:  # captions still reach the writer; pixels do not
            for f in shown.iterdir():
                if f.name != "info.json":
                    f.unlink()
        sa.SectionWritingAgent(str(lit / "outline_v1.json"), str(rd / "with_introduction.tex"), str(inp / "idea_sparse.md"),
                               str(inp / "experimental_log.md"), str(lit / "citation_map.json"), str(shown / "info.json"),
                               str(inp / "guidelines.md"), cfg["writer_model"]).run(str(rd / "draft_raw.tex"))
        (rd / "draft.tex").write_text(restore_fixed((rd / "draft_raw.tex").read_text(encoding="utf-8"), template), encoding="utf-8")
    stage("sections", rd / "draft.tex", write_sections)

    ms.mkdir(exist_ok=True)
    shutil.copytree(inp / "figures", ms / "figures", dirs_exist_ok=True)
    for f in ("references.bib", "plos2025.bst"):
        shutil.copy2(inp / f, ms / f)
    cur = (rd / "draft.tex").read_text(encoding="utf-8")
    worklog = [dict(step="draft", problems=guard(cur, evidence, keys))]
    print("[guard] draft:", worklog[0]["problems"] or "clean")

    def ask(name, body, parse):
        return bounded(contents=[types.Part.from_text(text=body)], result_parsing_func=parse,
                       model_name=cfg["critic_model" if name == "critique" else "writer_model"],
                       generation_configs={"system_instruction": prompt(name)})["parsed_response"]

    library = json.dumps({k: {"title": r["title"], "abstract": r["abstract"]} for k, r in refs.items()}, ensure_ascii=False)
    for i in range(1, cfg["refinement_rounds"] + 1):
        ctx = (f"--- experimental_log.md ---\n{log_text}\n--- guidelines ---\n{(inp / 'guidelines.md').read_text(encoding='utf-8')}"
               f"\n--- reference library ---\n{library}\n--- manuscript ---\n{cur}")
        cpath, rpath = rd / f"critique{i}.json", rd / f"revision{i}.tex"
        stage(f"critique{i}", cpath, lambda: cpath.write_text(
            json.dumps(ask("critique", ctx, gu.parse_gemini_json_results), indent=1, ensure_ascii=False), encoding="utf-8"))
        issues = json.loads(cpath.read_text(encoding="utf-8")).get("issues", [])
        found = guard(cur, evidence, keys)
        if not found and not any(x.get("fix_by") == "text" for x in issues):
            break
        fixes = json.dumps(issues + [dict(severity="high", problem=p, fix_by="text", suggestion="remove or correct") for p in found])
        stage(f"revise{i}", rpath, lambda: rpath.write_text(
            ask("revise", f"--- critique ---\n{fixes}\n{ctx}", gu.parse_gemini_latex_results), encoding="utf-8"))
        # Accept on evidence, never on a model-assigned score.
        try:
            new = restore_fixed(rpath.read_text(encoding="utf-8"), template)
            (ms / "candidate.tex").write_text(new, encoding="utf-8")
            built, _ = compile_tex(ms, "candidate")
            probs = guard(new, evidence, keys)
            lost = (new.count("[PENDING") < cur.count("[PENDING"))
            worse = set(probs) - set(found)
            ok = built and not worse and not lost
            why = [] if ok else (["does not compile"] if not built else []) + sorted(worse) + (["removed a PENDING marker"] if lost else [])
        except ValueError as e:
            ok, probs, why = False, [], [str(e)]
        worklog.append(dict(step=f"revise{i}", accepted=ok, rejected_because=why, problems=probs))
        print(f"[guard] revision {i}:", "accepted" if ok else f"rejected: {why}")
        if ok:
            cur = new
    for f in ms.glob("candidate.*"):
        f.unlink()
    (rd / "worklog.json").write_text(json.dumps(worklog, indent=1), encoding="utf-8")
    (ms / "manuscript.tex").write_text(cur, encoding="utf-8")
    # PLOS wants no graphics in the manuscript file; figures are uploaded separately.
    (ms / "manuscript_plos.tex").write_text(re.sub(r"\\includegraphics(\[[^\]]*\])?\{[^}]*\}", "", cur), encoding="utf-8")
    for stem in ("manuscript", "manuscript_plos"):
        ok, errs = compile_tex(ms, stem)
        print(f"[latex] {stem}: {'built' if ok else 'FAILED'}; messages: {sorted(set(errs)) or 'none'}")
    print(f"[usage] ${meter.spent:.4f} over {len(open(rd / 'usage.jsonl').readlines())} calls (cap ${cap:g})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True, choices=["development", "manuscript"])
    ap.add_argument("--backend", default="gemini", choices=["gemini", "stub"])
    ap.add_argument("--execute", action="store_true", help="without this, only preflight and cost estimate run")
    ap.add_argument("--max-usd", type=float)
    ap.add_argument("--run-id")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--cutoff", default=dt.date.today().strftime("%Y-%m"))
    a = ap.parse_args()
    if not sys.flags.utf8_mode:  # upstream opens files without an encoding, which breaks on Windows
        sys.exit(subprocess.run([sys.executable, "-X", "utf8", *sys.argv]).returncode)
    load_env()
    cfg = yaml.safe_load(open(PUB / f"config/{a.config}.yaml"))
    calls, exp, worst = estimate(cfg, yaml.safe_load(open(PUB / "config/prices.yaml")))
    print(f'mode={cfg["mode"]} writer={cfg["writer_model"]} calls={len(calls)}')
    print(f"estimated cost: expected ${exp:.2f}, ceiling without retries ${worst:.2f}")
    fail, note = preflight(cfg, a)
    print("\n".join(["note: " + n for n in note] + ["BLOCKED: " + f for f in fail]) or "preflight: clear")
    if not a.execute:
        return 0
    if fail:
        print("Not started.")
        return 2

    rid = a.run_id or f'{"smoke_test" if a.config == "development" else "v001"}/{dt.datetime.now():%Y%m%d-%H%M%S}-{a.backend}'
    rd = PUB / "runs" / rid
    mat = PUB / cfg["materials_dir"]
    src = {f: mat / f for f in ("idea_sparse.md", "experimental_log.md")}
    src |= {f"figures/{p.name}": p for p in (mat / "figures").iterdir()}
    src |= {p.name: p for p in (PUB / "templates/plos").iterdir()}
    src |= {"reference_details.json": PUB / cfg["reference_details"],
            "references.bib": mat / "references.bib" if cfg["mode"] == "development" else PUB / "literature/verified_references.bib"}
    sums = {k: sha256(p.read_bytes()) for k, p in src.items()}
    sums |= {f"prompt/{p.name}": sha256(p.read_bytes()) for p in PROMPTS.iterdir()}
    man = rd / "run_manifest.json"
    if rd.exists():
        if not a.resume:
            sys.exit(f"{rd} exists; previous versions are never overwritten (use --resume or a new --run-id)")
        old = json.loads(man.read_text())
        if old["inputs"] != sums or old["config"] != cfg:
            sys.exit("inputs or config changed since this run started; start a new run")
    else:
        for k, p in src.items():
            (rd / "inputs" / k).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, rd / "inputs" / k)
        man.write_text(json.dumps(dict(run_id=rid, started=dt.datetime.now().isoformat(timespec="seconds"), backend=a.backend,
                       thesis_commit=git("rev-parse", "HEAD"), thesis_dirty=bool(git("status", "--porcelain")), paper_orchestra=PO_SHA,
                       max_usd=a.max_usd, config=cfg, inputs=sums), indent=1))
    status = "failed"
    with contextlib.redirect_stdout(Tee(rd / "run.log")):
        try:
            run(cfg, a, rd)
            status = "complete"
        except SpendCapReached as e:
            status = f"stopped: {e}"
        except Exception as e:
            import traceback
            print(traceback.format_exc())
            status = f"failed: {type(e).__name__}"
        print("run status:", status)
    m = json.loads(man.read_text())
    m.update(status=redact(status), finished=dt.datetime.now().isoformat(timespec="seconds"))
    man.write_text(json.dumps(m, indent=1))
    print("output:", rd)
    return 0 if status == "complete" else 1


if __name__ == "__main__":
    sys.exit(main())
