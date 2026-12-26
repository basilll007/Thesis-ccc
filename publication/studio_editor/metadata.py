"""Line numbers are one-based, inclusive, as in the manuscript editor."""
import re
from collections import Counter

FIXED = re.compile(r"(?ms)^%%FIXED-START (\w+)\n.*?^%%FIXED-END \1(?=\n|$)")
PENDING = re.compile(r"\[PENDING[^\]]*\]")
HEAD = r"\end{flushleft}"
LIMITS = {"abstract": {"maxWords": 300}, "author summary": {"minWords": 150, "maxWords": 200}}


def protected(tex):
    return (tex.partition(HEAD)[:2], FIXED.findall(tex),
            [b.group() for b in FIXED.finditer(tex)], tex.count("%%FIXED-"))


def validate(original, tex):
    if protected(original) != protected(tex):
        raise ValueError("Restore the title, preamble and all author-owned blocks before saving.")
    if Counter(PENDING.findall(original)) - Counter(PENDING.findall(tex)):
        raise ValueError("Preserve every pending author marker.")
    if tex.count(r"\end{document}") != 1 or not tex.rstrip().endswith(r"\end{document}"):
        raise ValueError("Keep the document ending intact.")


def metadata(tex):
    def line(offset):
        return tex.count("\n", 0, offset) + 1

    blocks = [dict(name=b[1], startLine=line(b.start()), endLine=line(b.end()))
              for b in FIXED.finditer(tex)]
    pending = [dict(line=line(m.start()), text=m.group()) for m in PENDING.finditer(tex)]
    headings = list(re.finditer(r"(?m)^[ \t]*\\section\*?\{([^}]+)\}", tex))
    sections = []
    for i, heading in enumerate(headings):
        end = headings[i + 1].start() if i + 1 < len(headings) else len(tex)
        body = tex[heading.end():end]
        name = heading[1]
        words = re.sub(r"(?m)%.*|\\\w+\*?(?:\[[^]]*\])?(?:\{[^}]*\})?", " ", body)
        sections.append(dict(
            id=re.sub(r"\W+", "-", name.lower()), name=name,
            startLine=line(heading.end()), endLine=line(end - 1),
            wordCount=len(re.findall(r"\b\w+\b", words)), **LIMITS.get(name.lower(), {}),
            hasFixedBlock="%%FIXED-" in body, pendingCount=len(PENDING.findall(body)),
            citationKeys=sorted({k.strip() for keys in re.findall(r"\\cite\{([^}]+)\}", body)
                                 for k in keys.split(",")}),
            figureRefs=re.findall(r"\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}", body),
        ))
    issues = []
    for match in re.finditer(r"(?i)\b(groundbreaking|revolutionary|delve into|it is worth noting that)\b", tex):
        issues.append(dict(category="hype" if " " not in match.group() else "cliche",
                           severity="warning", line=line(match.start()), token=match.group(),
                           message="Replace this phrase with a precise description."))
    return dict(sections=sections, fixedBlocks=blocks, pendingMarkers=pending,
                antiSlop=dict(passed=not issues, score=max(0, 100 - 5 * len(issues)), issues=issues))
