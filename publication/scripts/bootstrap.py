"""Install, then prove, that this pipeline is ready to run on this machine.

  python bootstrap.py --check     verify only, change nothing
  python bootstrap.py             install what can be installed unattended, then verify

Every check either passes or says exactly what to do. It never touches credentials: put your key
in publication/.env by hand. Exit code 0 means READY. Safe to re-run.
"""
import argparse, os, shutil, subprocess, sys, tempfile
from pathlib import Path

PUB = Path(__file__).resolve().parents[1]
REPO, PO = PUB.parent, PUB / "paper-orchestra"
SHA = "93a0d18f4d099aacf786c329e274f2c50777243f"
URL = "https://github.com/google-research/paper-orchestra"
PINNED = "6806601"  # pre-merge commit a withdrawn claim is pinned to; an ancestor of main


def sh(*c, **k):
    return subprocess.run(c, capture_output=True, text=True, errors="replace", **k)


# ---------------------------------------------------------------- checks
def c_checkout():
    if not PO.exists():
        return False, f"not cloned. Run without --check, or: git clone {URL} && git -C paper-orchestra checkout {SHA[:12]}"
    head = sh("git", "-C", str(PO), "rev-parse", "HEAD").stdout.strip()
    if head != SHA:
        return False, f"at {head[:12]}, expected the pinned {SHA[:12]}. git -C paper-orchestra checkout {SHA}"
    if sh("git", "-C", str(PO), "status", "--porcelain").stdout.strip():
        return False, "checkout has local edits. It must stay pristine; adapt it at run time instead"
    return True, f"pinned at {SHA[:12]}, unmodified"


def c_po_usable():
    """The agents must import and the upstream CLI must run, not merely exist on disk."""
    if not PO.exists():
        return False, "no checkout"
    code = ("import sys; sys.path.insert(0, r'%s');"
            "import methods.agents.outline_agent, methods.agents.section_writing_agent,"
            "methods.agents.literature_review_agent, utils.gemini_utils; print('ok')" % PO)
    r = sh(sys.executable, "-X", "utf8", "-c", code)
    if "ok" not in r.stdout:
        return False, f"agents will not import: {(r.stderr or '').strip().splitlines()[-1:] or '?'}"
    r = sh(sys.executable, "-X", "utf8", str(PO / "paper_writing_cli.py"), "--help")
    if r.returncode:
        return False, "upstream CLI does not run"
    return True, "agents import and the upstream CLI runs"


def c_deps():
    missing = []
    for m in ("google.genai", "yaml", "requests", "pymupdf", "dotenv", "pydantic"):
        if sh(sys.executable, "-c", f"import {m}").returncode:
            missing.append(m)
    if missing:
        return False, f"missing {missing}. pip install -r paper-orchestra/requirements.txt pyyaml pytest requests"
    return True, "python dependencies present"


def c_latex():
    sys.path.insert(0, str(PUB / "scripts"))
    from common import tex_cmd
    exe = tex_cmd("pdflatex")
    if not exe:
        return False, "pdflatex not found. See SETUP.md step 3 (project-local TinyTeX), or put a TeX on PATH"
    if not tex_cmd("bibtex"):
        return False, "bibtex not found alongside pdflatex"
    with tempfile.TemporaryDirectory() as d:
        Path(d, "t.tex").write_text(r"\documentclass{article}\usepackage{changepage,cite,lineno,"
                                    r"microtype,lastpage,fancyhdr,graphicx,amsmath,marvosym}"
                                    r"\begin{document}ok\end{document}", encoding="utf-8")
        r = sh(exe, "-no-shell-escape", "-interaction=nonstopmode", "t.tex", cwd=d)
        if not Path(d, "t.pdf").exists():
            bad = [l for l in r.stdout.splitlines() if l.startswith("!")][:1]
            return False, f"TeX cannot compile the PLOS packages: {bad or 'unknown'}. tlmgr install the missing one"
    return True, "pdflatex compiles the PLOS package set"


def c_artifacts():
    missing = [p for p in ("results/benchmark_summary.csv", "experiments/matched_ccc_baseline/outputs",
                           "results/pdac/phaseD", "model_dev/results/v2_phase1",
                           "results/translational/phaseB/v2_correction") if not (REPO / p).exists()]
    if missing:
        return False, f"thesis artifacts missing: {missing}. Clone the full repository, not just publication/"
    if sh("git", "-C", str(REPO), "cat-file", "-e", f"{PINNED}^{{commit}}").returncode:
        return False, f"commit {PINNED} absent; a withdrawn claim is pinned to it. Clone main with full history (no --depth)"
    return True, "thesis artifacts and pinned history present"


def c_prices():
    import yaml
    prices = yaml.safe_load((PUB / "config/prices.yaml").read_text(encoding="utf-8"))
    bad = []
    for p in ("development", "manuscript"):
        cfg = yaml.safe_load((PUB / f"config/{p}.yaml").read_text(encoding="utf-8"))
        bad += [f'{p}:{cfg[k]}' for k in ("writer_model", "critic_model") if cfg[k] not in prices]
    if bad:
        return False, f"models with no recorded price: {bad}. The spend cap refuses them; add them to config/prices.yaml"
    return True, "every configured model has a verified price"


def c_evidence():
    r = sh(sys.executable, "-X", "utf8", str(PUB / "scripts/validate_evidence.py"), cwd=str(PUB / "scripts"))
    if r.returncode:
        return False, "claims do not reproduce from their artifacts. Run scripts/validate_evidence.py for detail"
    return True, (r.stdout.strip().splitlines() or ["claims reproduce"])[0]


def c_env():
    if not (PUB / ".env").exists():
        return None, "no .env. Needed only for a paid run: copy .env.example to .env and paste the key in with an editor"
    if sh("git", "-C", str(PUB), "check-ignore", "-q", ".env").returncode:
        return False, ".env exists but is NOT git-ignored. Fix before committing anything"
    return True, ".env present and git-ignored (contents not read)"


CHECKS = [("paper-orchestra checkout", c_checkout), ("paper-orchestra usable", c_po_usable),
          ("python dependencies", c_deps), ("latex toolchain", c_latex),
          ("thesis artifacts", c_artifacts), ("model prices", c_prices),
          ("evidence layer", c_evidence), ("credentials", c_env)]


def install():
    if not PO.exists() or sh("git", "-C", str(PO), "rev-parse", "HEAD").stdout.strip() != SHA:
        if PO.exists():
            shutil.rmtree(PO, ignore_errors=True)
        print(f"cloning {URL} at {SHA[:12]} ...")
        if sh("git", "clone", "--quiet", URL, str(PO)).returncode or sh("git", "-C", str(PO), "checkout", "--quiet", SHA).returncode:
            print("  clone failed: check network access to github.com")
    ok, _ = c_deps()
    if not ok and (PO / "requirements.txt").exists():
        print("installing python dependencies ...")
        sh(sys.executable, "-m", "pip", "install", "-q", "-r", str(PO / "requirements.txt"), "pyyaml", "pytest", "requests")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="verify only, change nothing")
    if not ap.parse_args().check:
        install()
    blocking = optional = 0
    for name, fn in CHECKS:
        try:
            ok, msg = fn()
        except Exception as e:
            ok, msg = False, f"check itself failed: {type(e).__name__}: {e}"
        print(f"  {'ok  ' if ok else 'note' if ok is None else 'FAIL'}  {name}: {msg}")
        blocking += ok is False
        optional += ok is None
    print()
    if blocking:
        print(f"NOT READY: {blocking} blocking problem(s) above. Fix them before changing anything here.")
        return 1
    print("READY" + (f" ({optional} optional item(s) noted; a paid run also needs .env)" if optional else ""))
    print("Next: cd scripts && python collect_evidence.py && python validate_evidence.py")
    return 0


if __name__ == "__main__":
    sys.exit(main())
