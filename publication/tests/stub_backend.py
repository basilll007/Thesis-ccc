"""Offline stand-in for the Gemini client. It misbehaves on purpose: it invents an author, edits the
preamble, and its revision adds an unsupported number (unless STUB_GOOD=1)."""
import json, os, re
from types import SimpleNamespace as NS

WORDS = "We tossed two imaginary coins to check that a writing tool copies its inputs faithfully. ".split()
OUTLINE = {"plotting_plan": [], "intro_related_work_plan": {"introduction_strategy": {"hook_hypothesis": "", "problem_gap_hypothesis": "", "search_directions": []},
           "related_work_strategy": {"overview": "", "subsections": []}}, "section_plan": [{"section_title": "Results", "subsections": [{"subsection_title": "Coins", "content_bullets": ["report"], "claim_ids": ["C01", "C02"], "citation_hints": []}]}]}


def text_of(c):
    if isinstance(c, str): return c
    if isinstance(c, (list, tuple)): return "\n".join(map(text_of, c))
    if getattr(c, "parts", None): return text_of(c.parts)
    return getattr(c, "text", None) or ""


def fill(tex, name, body):
    return tex.replace(f"\\section*{{{name}}}\n", f"\\section*{{{name}}}\n{body}\n", 1)


class StubClient:
    def __init__(self): self.models = self

    def generate_content(self, model, contents, config):
        t, s = text_of(contents), text_of(config.system_instruction or "")
        doc = lambda x: x[x.rindex("\\documentclass"):x.rindex("\\end{document}") + 14]
        wrap = lambda x: f"```latex\n{x}\n```"
        if "Task: plan the manuscript" in t: out = json.dumps(OUTLINE)
        elif "write only the Introduction" in s:
            tex = json.loads(contents[1])["template.tex"]
            out = wrap(fill(tex, "Introduction", "Permutation p-values need care~\\cite{Phipson2010}. This synthetic exercise tests a writing tool. The aim was to copy given numbers without change, and this was achieved in the sense that every number below comes from the supplied log."))
        elif "complete template.tex by writing" in s:
            tex = doc(t).replace("[PENDING: author names, order and affiliations, to be supplied by the authors]", "Jane Invented, Imaginary University")
            tex = tex.replace("\\usepackage{cite}", "\\usepackage{cite}\\usepackage{booktabs}")
            tex = fill(tex, "Abstract", "Two synthetic coins were tossed 200 times each. Coin A gave a fraction of heads of 0.52 and coin B gave 0.655. The data are invented and describe nothing real.")
            tex = fill(tex, "Author summary", " ".join((WORDS * 20)[:170]))
            tex = fill(tex, "Results", "\\subsection*{Coin B gave more heads than expected}\nCoin A gave 104 heads in 200 tosses ($p=0.61$) and coin B gave 131 ($p=0.002$; Fig~\\ref{fig1}).\n% claims: C01, C02\n\n\\begin{figure}[!h]\n\\centering\n\\includegraphics[width=\\linewidth]{figures/fig1_coins.png}\n\\caption{\\textbf{Fractions of heads.} Two synthetic coins.}\n\\label{fig1}\n\\end{figure}")
            tex = fill(tex, "Discussion", "Coin B departed from an even fraction and coin A was compatible with it. The data are invented, so the result has no meaning outside this software test.")
            tex = fill(tex, "Materials and methods", "Heads were counted in 200 tosses per coin and compared with 0.5 using 500 permutations with seed 42. No real experiment was carried out for this test.")
            out = wrap(fill(tex, "Supporting information", "[PENDING VALIDATION: supporting information list]"))
        elif "internal quality checker" in s:
            out = json.dumps({"issues": [{"severity": "low", "location": "Discussion", "problem": "short", "evidence": "", "fix_by": "text", "suggestion": "expand"}]})
        elif "revise the manuscript using" in s:
            add = "The exercise is only a software test." if os.environ.get("STUB_GOOD") else "Accuracy reached 99.7\\%."
            out = wrap(doc(t).replace("The data are invented, so", add + " The data are invented, so"))
        else: raise RuntimeError("stub: unrecognised request")
        return NS(text=out, usage_metadata=NS(prompt_token_count=len(t) // 4, candidates_token_count=len(out) // 4, thoughts_token_count=0))
