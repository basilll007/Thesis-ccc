"""Offline multi-agent stub backend for BioPaperStudio.

Simulates all 4 parallel specialist writers, the front-matter editor, all 4 parallel
editorial reviewers, and the revision step — with a tiny artificial sleep to prove
true concurrent execution, plus a deliberate AI-slop phrase in Discussion (when
STUB_SLOP=1) so tests verify the anti-slop detector catches and cleans it!
"""
from __future__ import annotations

import json
import os
import time
from types import SimpleNamespace as NS

WORDS = (
    "We tested a synthetic coin dataset to verify that our multi-agent writing system "
    "assembles every section, checks style rules, and builds a valid Overleaf archive. "
).split()

OUTLINE = {
    "plotting_plan": [],
    "intro_related_work_plan": {
        "introduction_strategy": {"hook_hypothesis": "test", "problem_gap_hypothesis": "test", "search_directions": []},
        "related_work_strategy": {"overview": "", "subsections": []},
    },
    "section_plan": [
        {
            "section_title": "Results",
            "subsections": [{"subsection_title": "Coin B gave more heads than expected", "content_bullets": ["report"], "claim_ids": ["C01", "C02"], "citation_hints": []}],
        }
    ],
}


class StubBioClient:
    def __init__(self):
        self.models = self

    def generate_content(self, model, contents, config):
        sys_inst = getattr(config, "system_instruction", "") or ""
        t = contents if isinstance(contents, str) else str(contents)
        time.sleep(0.05)  # proves parallel wall-clock overlap

        if "Task: plan the manuscript" in t:
            out = json.dumps(OUTLINE)
        elif "Introduction Specialist" in sys_inst:
            out = (
                "```latex\n"
                "Permutation p-values require finite-sample correction~\\cite{Phipson2010}. "
                "This synthetic exercise verifies the multi-agent manuscript builder. "
                "We aimed to assemble a valid Overleaf package without inventing numbers, and this aim was achieved.\n"
                "```"
            )
        elif "Results Specialist" in sys_inst:
            out = (
                "```latex\n"
                "\\subsection*{Coin B gave more heads than expected}\n"
                "Coin A produced 104 heads in 200 tosses ($p=0.61$). "
                "Coin B produced 131 heads in 200 tosses ($p=0.002$; Fig~\\ref{fig1}). "
                "These counts test software plumbing rather than biology.\n"
                "% claims: C01, C02\n\n"
                "\\begin{figure}[!h]\n"
                "\\centering\n"
                "\\includegraphics[width=\\linewidth]{figures/fig1_coins.png}\n"
                "\\caption{\\textbf{Fractions of heads.} Two synthetic coins.}\n"
                "\\label{fig1}\n"
                "\\end{figure}\n"
                "```"
            )
        elif "Materials and Methods Specialist" in sys_inst:
            out = (
                "```latex\n"
                "\\subsection*{Synthetic toss design}\n"
                "Heads were counted across 200 tosses per coin and evaluated with 500 permutations using seed 42. "
                "No real experiment or patient data were used.\n"
                "```"
            )
        elif "Discussion Specialist" in sys_inst:
            slop = "Notably, this comprehensive exercise underscores a pivotal paradigm shift. " if os.environ.get("STUB_SLOP") else ""
            out = (
                "```latex\n"
                f"{slop}Coin B departed from an even fraction, whereas coin A remained compatible with it. "
                "\\subsection*{Limitations}\n"
                "All data are synthetic and serve solely to test the software workflow.\n"
                "```"
            )
        elif "Managing Editor & Front-Matter Specialist" in sys_inst:
            out = json.dumps({
                "abstract": "Two synthetic coins were tossed 200 times each to verify the multi-agent writing system. Coin A gave 104 heads (0.52) and coin B gave 131 heads (0.655). The data are invented and describe nothing real.",
                "author_summary": " ".join((WORDS * 15)[:170]),
                "supporting_information": "[PENDING VALIDATION: supporting information list]",
            })
        elif "Statistical & Reproducibility Reviewer" in sys_inst:
            out = json.dumps({"reviewer": "statistics", "issues": []})
        elif "Domain Biology & Spatial Transcriptomics Reviewer" in sys_inst:
            out = json.dumps({"reviewer": "biology", "issues": []})
        elif "Scope & Format Editor" in sys_inst:
            out = json.dumps({"reviewer": "journal_scope", "issues": []})
        elif "Anti-AI-Slop Senior Scientific Copyeditor" in sys_inst:
            issues = [{"severity": "high", "location": "Discussion", "problem": "AI cliché opener", "evidence": "Notably...", "fix_by": "text", "suggestion": "Delete the cliché sentence."}] if os.environ.get("STUB_SLOP") else []
            out = json.dumps({"reviewer": "anti_slop", "issues": issues})
        elif "revise the manuscript" in sys_inst.lower():
            # Clean out the deliberate AI-slop phrase when revising
            doc = t[t.rindex("\\documentclass"): t.rindex("\\end{document}") + 14]
            doc = doc.replace("Notably, this comprehensive exercise underscores a pivotal paradigm shift. ", "")
            out = f"```latex\n{doc}\n```"
        else:
            raise RuntimeError(f"StubBioClient: unrecognized prompt header: {sys_inst[:80]!r}")

        return NS(
            text=out,
            usage_metadata=NS(prompt_token_count=len(t) // 4, candidates_token_count=len(out) // 4, thoughts_token_count=0),
        )
