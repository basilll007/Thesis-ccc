"""Shared paths and helpers for the publication pipeline."""
import csv, functools, hashlib, io, json, os, re, subprocess
from pathlib import Path

PUB = Path(__file__).resolve().parents[1]
REPO = PUB.parent
PO = PUB / "paper-orchestra"
PO_SHA = "93a0d18f4d099aacf786c329e274f2c50777243f"


def git(*a, binary=False):
    r = subprocess.run(["git", "-C", str(REPO), *a], capture_output=True, check=True)
    return r.stdout if binary else r.stdout.decode("utf-8", "replace").strip()


@functools.lru_cache(None)
def artifact_bytes(path):
    """'a/b.csv' reads the working tree; 'ref:a/b.csv' reads a file from a git branch."""
    if ":" in path:
        return git("show", path, binary=True)
    return (REPO / path).read_bytes()


def sha256(b):
    return hashlib.sha256(b).hexdigest()


@functools.lru_cache(None)
def artifact_commit(path):
    """Commit that last touched the artifact, or UNTRACKED / <sha>+modified."""
    if ":" in path:
        ref, p = path.split(":", 1)
        return git("log", "-1", "--format=%h", ref, "--", p)
    if not git("ls-files", "--", path):
        return "UNTRACKED"
    return git("log", "-1", "--format=%h", "--", path) + ("+modified" if git("status", "--porcelain", "--", path) else "")


def read_rows(path):
    return list(csv.DictReader(io.StringIO(artifact_bytes(path).decode("utf-8-sig"))))


def read_json(path):
    return json.loads(artifact_bytes(path).decode("utf-8"))


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def load_env():
    """Load publication/.env without printing anything. Real environment variables win."""
    p = PUB / ".env"
    if p.exists():
        for line in p.read_text(encoding="utf-8-sig").splitlines():
            m = re.match(r"\s*([A-Z0-9_]+)\s*=\s*(.*?)\s*$", line)
            if m and m[2] and not m[2].startswith("<"):
                os.environ.setdefault(m[1], m[2].strip("\"'"))


def tex_bin():
    for d in (PUB / "tools/TinyTeX/bin").glob("win*"):
        return d
    return None


# ---- number tracing (used by the refinement guard and by check_manuscript.py) ----
_NUM = re.compile(r"(?<![A-Za-z0-9_.])[-−]?\d[\d,]*(?:\.\d+)?(?:[eE][-+]?\d+)?")


def numbers(text):
    """Numeric tokens in text as canonical floats, sign dropped (dashes are ambiguous in prose)."""
    out = set()
    for t in _NUM.findall(text.replace("\\,", "").replace("{,}", ",")):
        try:
            out.add(abs(float(t.replace(",", "").replace("−", "-"))))
        except ValueError:
            pass
    return out


_STRIP = [r"(?s)^.*?\\begin\{document\}", r"(?m)(?<!\\)%.*$",
          r"\\(?:cite|ref|eqref|label|nameref|includegraphics|bibliography|bibliographystyle|url|href|input"
          r"|vspace|hspace|textsuperscript|newgeometry|setlength)\*?(?:\[[^\]]*\])?\{[^}]*\}",
          r"\\begin\{(?:tabular|adjustwidth|figure|table)\*?\}(?:\[[^\]]*\])?(?:\{[^}]*\})*"]


def tex_numbers(tex):
    for p in _STRIP:
        tex = re.sub(p, " ", tex)
    return numbers(tex)


def untraced(tex, evidence_text):
    """Numbers in the manuscript that are not in the evidence, allowing percent/fraction and rounding."""
    ev = numbers(evidence_text)
    pool = ev | {round(v * 100, 10) for v in ev} | {v / 100 for v in ev}
    bad = []
    for n in sorted(tex_numbers(tex)):
        if n in pool or (n == int(n) and n <= 10):
            continue
        dec = max(0, len(repr(n).split(".")[1]) if "." in repr(n) and not n.is_integer() and "e" not in repr(n) else 0)
        if dec and any(round(v, dec) == n for v in pool):
            continue
        bad.append(n)
    return bad
