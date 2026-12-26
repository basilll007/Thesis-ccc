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
        ref = path.split(":", 1)[0]
        try:
            return git("show", path, binary=True)
        except subprocess.CalledProcessError:
            raise FileNotFoundError(
                f"cannot read {path}: git ref {ref!r} does not resolve in this clone. "
                f"If the branch was merged or archived, point the claim at the working-tree path, "
                f"or fetch the ref (git fetch origin {ref}:{ref})") from None
    p = REPO / path
    if not p.exists():
        raise FileNotFoundError(f"artifact missing from the working tree: {path}")
    return p.read_bytes()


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
    """Directory of the project-local TeX binaries, whatever the platform, else None."""
    for d in sorted((PUB / "tools/TinyTeX/bin").glob("*")):
        if d.is_dir():
            return d
    return None


def tex_cmd(exe):
    """Full path to a TeX program: the project-local copy first, then one already on PATH."""
    import shutil
    d = tex_bin()
    if d:
        p = d / (exe + (".exe" if os.name == "nt" else ""))
        if p.exists():
            return str(p)
    return shutil.which(exe)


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
