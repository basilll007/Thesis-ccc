"""Deterministic Anti-AI-Slop & Scientific Biology Prose Auditor.

Checks a LaTeX manuscript (or plain section text) for LLM writing clichés, hype words,
throat-clearing openers, formulaic contrasts, robotic transitions, em-dash chains,
sentence-length uniformity (low burstiness), and unitalicized human gene symbols.

Returns a structured JSON report and a 0-100 human-scientific-prose score (100 = clean).
Used BOTH inside run_bio_studio.py's parallel editorial panel AND as a standalone CLI:
  python anti_slop.py runs/bio_v001/<run>/manuscript/manuscript.tex
"""
from __future__ import annotations

import argparse
import json
import re
import statistics
import sys
from pathlib import Path

BANNED_WORDS = [
    r"\bdelve[sd]?\b", r"\btapestry\b", r"\bleverag(?:e[sd]?|ing)\b",
    r"\bseamless(?:ly)?\b", r"\bcomprehensive(?:ly)?\b", r"\bholistic(?:ally)?\b",
    r"\blandscape\b", r"\bpivotal\b", r"\brealm\b", r"\bharness(?:ed|es|ing)?\b",
    r"\btestament\b", r"\bunderscor(?:e[sd]?|ing)\b", r"\bbeacon\b",
    r"\bsynerg(?:y|istic)\b", r"\bgroundbreaking\b", r"\bgame[- ]chang(?:er|ing)\b",
    r"\brevolutioniz(?:e[sd]?|ing)\b", r"\bparadigm shift\b", r"\bshed(?:s|ding)? light on\b",
    r"\bpav(?:e[sd]?|ing) the way\b", r"\bmultifaceted\b", r"\bintricate\b",
    r"\bnuanced\b", r"\bcompelling\b", r"\bnotably\b", r"\bcrucially\b",
    r"\bremarkably\b", r"\binterestingly\b", r"\bimportantly\b", r"\bundeniably\b",
    r"\bnovel\b", r"\bstate[- ]of[- ]the[- ]art\b", r"\bcutting[- ]edge\b",
    r"\btransformative\b", r"\bdramatic(?:ally)?\b", r"\bstriking(?:ly)?\b",
    r"\bit is worth noting\b", r"\bit is important to note\b",
    r"\bin conclusion\b", r"\bto conclude\b", r"\bin summary\b",
]

TEMPLATE_PATTERNS = [
    (r"\bin the rapidly evolving\b", "throat-clearing AI opener"),
    (r"\bin recent years,\s", "generic opener ('In recent years,')"),
    (r"\bwith the advent of\b", "generic opener ('With the advent of')"),
    (r"\bplays? a (?:crucial|vital|pivotal|key) role in\b", "filler importance template"),
    (r"\bnot (?:just|merely|only) [^.;]{3,60},?\s*but (?:also )?[^.;]{3,60}", "formulaic 'not just X, but Y' contrast"),
    (r"\bserves? as a\b", "weak 'serves as a' phrasing (use 'is' or a direct verb)"),
    (r"\bperformed an? (?:analysis|evaluation|assessment|investigation) of\b", "nominalization bloat (use 'analyzed'/'evaluated'/'assessed')"),
    (r"\bmoreover,|furthermore,|additionally,", "robotic transition word (limit or cut)"),
]

KNOWN_GENES = [
    "CXCL12", "CXCR4", "CD274", "PDCD1", "CD86", "CTLA4", "PTN", "SDC4",
    "EPCAM", "KRT8", "KRT18", "KRT19", "PTPRC", "COL1A1", "COL1A2", "PECAM1",
    "S100A4", "MMP2", "MAP3K8", "PIM1", "SNAI1", "DUSP2", "DUSP5", "CCND1", "MKI67",
    "FN1", "CD44", "SPP1", "TGFB1", "VEGFA", "EGFR",
]


def _extract_prose(tex: str) -> str:
    """Strip LaTeX preamble, comments, %%FIXED blocks, equations, and commands."""
    body = tex.split("\\begin{document}", 1)[-1].split("\\end{document}", 1)[0]
    body = re.sub(r"(?s)%%FIXED-START \w+\n.*?%%FIXED-END \w+", " ", body)
    body = re.sub(r"(?m)(?<!\\)%.*$", " ", body)
    body = re.sub(r"(?s)\\begin\{(?:equation|align|tabular|figure|table)\*?\}.*?\\end\{(?:equation|align|tabular|figure|table)\*?\}", " ", body)
    body = re.sub(r"(?s)\\\[.*?\\\]", " ", body)
    body = re.sub(r"\\(?:cite|ref|label|includegraphics|bibliography|bibliographystyle|url|href)\*?(?:\[[^\]]*\])?\{[^}]*\}", " ", body)
    body = re.sub(r"\\(?:section|subsection|subsubsection)\*?\{[^}]*\}", "\n", body)
    body = re.sub(r"\\textit\{([^}]*)\}", r"\1", body)
    body = re.sub(r"\\[a-zA-Z]+\*?(\[[^\]]*\])?", " ", body)
    body = re.sub(r"[{}$~]", " ", body)
    return re.sub(r"[ \t]+", " ", body).strip()


def _unitalicized_genes(tex: str) -> list[str]:
    """Find gene symbols appearing in prose without \\textit{...}."""
    body = tex.split("\\begin{document}", 1)[-1].split("\\end{document}", 1)[0]
    body = re.sub(r"(?s)%%FIXED-START \w+\n.*?%%FIXED-END \w+", " ", body)
    body = re.sub(r"(?m)(?<!\\)%.*$", " ", body)
    body = re.sub(r"\\(?:cite|ref|label|includegraphics)\*?\{[^}]*\}", " ", body)
    body = re.sub(r"\\textit\{[^}]*\}", " ", body)
    body = re.sub(r"\\emph\{[^}]*\}", " ", body)
    found = []
    for g in KNOWN_GENES:
        if re.search(rf"(?<![A-Za-z0-9_]){g}(?![A-Za-z0-9_])", body):
            found.append(g)
    return found


def audit_prose(tex_or_text: str) -> dict:
    prose = _extract_prose(tex_or_text)
    issues: list[dict] = []

    # 1. Banned AI cliché / hype words
    cliche_hits = []
    for pat in BANNED_WORDS:
        for m in re.finditer(pat, prose, re.I):
            ctx = " ".join(prose[max(0, m.start() - 35): m.end() + 35].split())
            cliche_hits.append(m.group(0))
            issues.append({
                "severity": "high",
                "type": "ai_cliche",
                "match": m.group(0),
                "context": ctx,
                "suggestion": f"Replace or delete '{m.group(0)}'; state the exact finding plainly.",
            })

    # 2. Formulaic LLM templates
    template_hits = []
    for pat, label in TEMPLATE_PATTERNS:
        for m in re.finditer(pat, prose, re.I):
            ctx = " ".join(prose[max(0, m.start() - 30): m.end() + 30].split())
            template_hits.append(label)
            issues.append({
                "severity": "medium",
                "type": "ai_template",
                "match": m.group(0),
                "context": ctx,
                "suggestion": f"Rewrite {label} into a direct declarative sentence.",
            })

    # 3. Em-dash overuse (> 1 per 200 words)
    words = prose.split()
    n_words = max(len(words), 1)
    n_emdash = tex_or_text.count("---") + tex_or_text.count("—")
    emdash_rate = n_emdash / (n_words / 200.0)
    if n_emdash >= 4 and emdash_rate > 1.5:
        issues.append({
            "severity": "medium",
            "type": "emdash_sprawl",
            "match": f"{n_emdash} em dashes in {n_words} words",
            "context": "",
            "suggestion": "Replace most em dashes with periods, semicolons, or parentheses.",
        })

    # 4. Sentence-length burstiness (human scientific prose varies; flat SD < 5 feels robotic)
    sents = [s.strip() for s in re.split(r"(?<=[.!?])\s+", prose) if len(s.split()) >= 4]
    sent_lens = [len(s.split()) for s in sents]
    mean_len = statistics.mean(sent_lens) if sent_lens else 0.0
    sd_len = statistics.pstdev(sent_lens) if len(sent_lens) >= 2 else 0.0
    if len(sent_lens) >= 8 and sd_len < 4.5:
        issues.append({
            "severity": "low",
            "type": "low_burstiness",
            "match": f"sentence length SD={sd_len:.1f} (mean={mean_len:.1f})",
            "context": "",
            "suggestion": "Mix short crisp sentences (8-14 words) with longer detailed ones (22-30 words).",
        })

    # 5. Unitalicized gene symbols (PLOS biology formatting rule)
    unital = _unitalicized_genes(tex_or_text)
    if unital:
        issues.append({
            "severity": "low",
            "type": "gene_italicization",
            "match": ", ".join(unital),
            "context": "",
            "suggestion": "Italicize human gene symbols in prose: e.g., \\textit{CXCL12}.",
        })

    # Compute transparent 0-100 human-scientific-prose score (penalty-based)
    penalty = (
        8 * len(cliche_hits)
        + 4 * len(template_hits)
        + (5 if any(i["type"] == "emdash_sprawl" for i in issues) else 0)
        + (4 if any(i["type"] == "low_burstiness" for i in issues) else 0)
        + min(6, len(unital))
    )
    score = max(0, 100 - penalty)

    return {
        "human_scientific_score": int(score),
        "n_words": n_words,
        "n_sentences": len(sent_lens),
        "sentence_len_mean": round(mean_len, 1),
        "sentence_len_sd": round(sd_len, 1),
        "n_cliche_hits": len(cliche_hits),
        "n_template_hits": len(template_hits),
        "n_emdashes": n_emdash,
        "unitalicized_genes": unital,
        "issues": issues,
        "passed": score >= 85 and len(cliche_hits) == 0,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("path", type=Path)
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args()
    res = audit_prose(a.path.read_text(encoding="utf-8"))
    if a.json:
        print(json.dumps(res, indent=2))
    else:
        print(f"Human-scientific prose score: {res['human_scientific_score']}/100 "
              f"(words={res['n_words']}, sents={res['n_sentences']}, len={res['sentence_len_mean']}±{res['sentence_len_sd']}, "
              f"cliches={res['n_cliche_hits']}, templates={res['n_template_hits']}, passed={res['passed']})")
        for i in res["issues"][:20]:
            print(f"  [{i['severity']}] {i['type']}: {i['match']} -> {i['suggestion']}")
    sys.exit(0 if res["passed"] else 1)


if __name__ == "__main__":
    main()
