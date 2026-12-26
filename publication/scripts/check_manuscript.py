"""Check a generated manuscript against PLOS format rules and the evidence layer.

  python check_manuscript.py runs/v001/<run>/manuscript/manuscript.tex
  python check_manuscript.py NEW.tex --diff OLD.tex      # which sections changed
FAIL = must be fixed; OPEN = needs a human. Submission-ready means neither remains.
"""
import argparse, csv, difflib, json, re, sys
from pathlib import Path
from common import PUB, untraced
from run_manuscript import BLOCK, cites, compile_tex

ORDER = ["Abstract", "Author summary", "Introduction", "Results", "Discussion", "Materials and methods",
         "Supporting information", "Acknowledgments"]
FORBIDDEN = {  # pattern -> reason
    r"hypoxi|surviv|prognos": "survival/hypoxia is out of scope and one version was withdrawn",
    r"scGPT|CellGemma|foundation model": "foundation models are out of scope",
    r"outperform|state[- ]of[- ]the[- ]art|superior to": "no completed benchmark supports superiority",
    r"we (?:discover|prove)|proves? that|demonstrates? (?:functional|causal)": "overclaim",
    r"GSE310352[^.]{0,80}replicat|independent replication|externally validated": "no verified independent cohort",
    r"\bno (?:signal|communication|interaction)\b[^.]{0,40}(?:exists|present|occurs)": "non-significance written as absence",
}


def sections(tex):
    parts = re.split(r"\\section\*?\{([^}]*)\}", tex)
    return dict(zip(parts[1::2], parts[2::2]))


def plain(s):
    s = re.sub(r"(?m)(?<!\\)%.*$", "", s)
    s = re.sub(r"\\(clearpage|linenumbers|newgeometry\{[^}]*\})", " ", s)
    s = re.sub(r"\\[a-zA-Z]+\*?(\[[^\]]*\])?", " ", s)
    return re.sub(r"[{}$~\\]", " ", s)


def check(tex, evidence, bibkeys, folder=None):
    F, O = [], []
    sec = sections(tex)
    names = [s for s in sec if s in ORDER]
    F += [f"missing section: {s}" for s in ORDER if s not in sec]
    if names != [s for s in ORDER if s in names]:
        F.append(f"section order is {names}")
    F += [f"non-PLOS section: {s}" for s in sec if s not in ORDER]
    F += [f"empty section: {s}" for s in ORDER[:6] if s in sec and len(plain(sec[s]).split()) < 20]
    na, ns = len(plain(sec.get("Abstract", "")).split()), len(plain(sec.get("Author summary", "")).split())
    if na > 300: F.append(f"abstract has {na} words (limit 300)")
    if not 150 <= ns <= 200: F.append(f"author summary has {ns} words (150-200)")
    if "\\cite" in sec.get("Abstract", ""): F.append("abstract contains citations")
    t = re.search(r"\\Large\s*\\textbf\{([^}]*)\}", tex)
    if not t: F.append("title not found")
    elif len(t[1]) > 250: F.append("title exceeds 250 characters")
    for p, why in {r"\\(input|include|externaldocument)\b": "\\input-style command", r"\\footnote": "footnote",
                   r"\\begin\{(figure|table)\*\}": "two-column float", r"\\(top|mid|bottom)rule": "booktabs rule",
                   r"\bFigure~?\\ref": "use Fig, not Figure"}.items():
        if re.search(p, tex): F.append(f"PLOS format: {why}")
    F += [f"citation not in verified bibliography: {k}" for k in sorted(cites(tex) - bibkeys)]
    body = BLOCK.sub("", tex)
    F += [f"number not traceable to evidence: {n:g}" for n in untraced(body, evidence)]
    text = plain(tex.split("\\begin{document}", 1)[-1])
    for p, why in FORBIDDEN.items():
        for m in re.finditer(p, text, re.I):
            O.append(f'wording "{" ".join(text[max(0, m.start() - 40):m.end() + 30].split())}": {why}')
    O += [f"placeholder: {m}" for m in re.findall(r"\[PENDING[^\]]*\]", tex)]
    labels, refs = set(re.findall(r"\\label\{([^}]*)\}", tex)), set(re.findall(r"\\ref\{([^}]*)\}", tex))
    F += [f"undefined reference: {r}" for r in sorted(refs - labels)]
    F += [f"figure never cited: {l}" for l in sorted(labels - refs) if l.startswith("fig")]
    if folder:
        F += [f"missing figure file: {g}" for g in re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}", tex) if not (folder / g).exists()]
    return F, O


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tex", type=Path)
    ap.add_argument("--diff", type=Path)
    a = ap.parse_args()
    path = a.tex.resolve()
    tex = path.read_text(encoding="utf-8")
    if a.diff:
        old, new = sections(a.diff.read_text(encoding="utf-8")), sections(tex)
        for s in dict.fromkeys([*old, *new]):
            d = [l for l in difflib.unified_diff(old.get(s, "").splitlines(), new.get(s, "").splitlines(), lineterm="", n=0) if l[:1] in "+-" and l[:3] not in ("+++", "---")]
            print(f"{s}: {'unchanged' if not d else f'{len(d)} changed lines'}")
            print("\n".join("   " + l for l in d))
        return 0
    run = path.parent.parent
    inp = run / "inputs"
    ev = "".join((inp / f).read_text(encoding="utf-8") for f in ("experimental_log.md", "idea_sparse.md"))
    keys = set(json.loads((inp / "reference_details.json").read_text(encoding="utf-8")))
    F, O = check(tex, ev, keys, path.parent)
    ok, errs = compile_tex(path.parent, path.stem)
    if not ok: F.append("LaTeX did not produce a PDF")
    F += ["LaTeX: " + e for e in sorted(set(errs))]
    if "TEST MATERIALS" in ev:
        O.append("TEST MATERIALS run: never submit")
    else:
        matrix = {r["claim_id"]: r for r in csv.DictReader(open(PUB / "evidence/claims_evidence_matrix.csv", encoding="utf-8"))}
        used = set(re.findall(r"\bC\d\d\b", " ".join(re.findall(r"% claims:.*", tex))))
        F += [f"uses excluded or unknown claim {c}" for c in sorted(used) if c not in matrix or matrix[c]["manuscript_use"] == "exclude"]
        O += [f"claim {c} lacks author approval" for c in sorted(used) if c in matrix and matrix[c]["author_approval"] != "APPROVED"]
        O += [f"main claim {c} is not tagged anywhere" for c, r in matrix.items() if r["manuscript_use"] == "main" and c not in used]
    print("\n".join(["FAIL " + x for x in F] + ["OPEN " + x for x in O]))
    print(f"{len(F)} failures, {len(O)} open items: " + ("submission-ready" if not F and not O else "NOT submission-ready"))
    return 1 if F else 0


if __name__ == "__main__":
    sys.exit(main())
