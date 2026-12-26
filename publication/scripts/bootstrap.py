"""Set up (or verify) this pipeline on a new machine.

  python bootstrap.py --check     report what is missing, change nothing
  python bootstrap.py             do what can be done unattended

Fetches the pinned PaperOrchestra commit and the Python dependencies. It does NOT install TeX
(platform-specific; see SETUP.md) and never touches credentials: put your key in publication/.env
by hand. Safe to re-run.
"""
import argparse, os, shutil, subprocess, sys
from pathlib import Path

PUB = Path(__file__).resolve().parents[1]
PO, SHA = PUB / "paper-orchestra", "93a0d18f4d099aacf786c329e274f2c50777243f"
URL = "https://github.com/google-research/paper-orchestra"


def sh(*c, **k):
    return subprocess.run(c, capture_output=True, text=True, **k)


def main():
    check = argparse.ArgumentParser().parse_known_args()[1] or "--check" in sys.argv
    todo, ok = [], []

    # 1. pinned external checkout
    head = sh("git", "-C", str(PO), "rev-parse", "HEAD").stdout.strip() if PO.exists() else ""
    if head == SHA:
        ok.append(f"paper-orchestra at {SHA[:12]}")
    elif check:
        todo.append("paper-orchestra missing or at the wrong commit")
    else:
        if PO.exists():
            shutil.rmtree(PO, ignore_errors=True)
        print(f"cloning {URL} at {SHA[:12]} ...")
        if sh("git", "clone", "--quiet", URL, str(PO)).returncode or sh("git", "-C", str(PO), "checkout", "--quiet", SHA).returncode:
            todo.append("clone failed: check network access to github.com")
        else:
            ok.append("paper-orchestra cloned and pinned")

    # 2. python dependencies
    try:
        import google.genai, yaml, requests, fitz  # noqa: F401
        ok.append("python dependencies present")
    except ImportError as e:
        req = PO / "requirements.txt"
        if check or not req.exists():
            todo.append(f"python dependencies missing ({e.name}); pip install -r paper-orchestra/requirements.txt pyyaml pytest requests")
        else:
            print("installing python dependencies ...")
            r = sh(sys.executable, "-m", "pip", "install", "-q", "-r", str(req), "pyyaml", "pytest", "requests")
            (ok if not r.returncode else todo).append("python dependencies" + ("" if not r.returncode else f" failed: {r.stderr[-200:]}"))

    # 3. TeX (never auto-installed: platform-specific and large)
    sys.path.insert(0, str(PUB / "scripts"))
    from common import tex_cmd
    ok.append("pdflatex found") if tex_cmd("pdflatex") else todo.append("pdflatex not found: see SETUP.md step 3")

    # 4. credentials, by hand only
    if (PUB / ".env").exists():
        ok.append(".env present (contents not read)")
    else:
        todo.append("no .env: copy .env.example to .env and paste your key in with an editor")

    # 5. thesis artifacts the evidence layer reads
    missing = [p for p in ("results/benchmark_summary.csv", "experiments/matched_ccc_baseline/outputs",
                           "results/pdac/phaseD", "model_dev/results/v2_phase1") if not (PUB.parent / p).exists()]
    ok.append("thesis artifacts present") if not missing else todo.append(f"thesis artifacts missing: {missing}")
    pinned = "6806601"  # pre-merge commit a withdrawn claim is pinned to; an ancestor of main
    if sh("git", "-C", str(PUB.parent), "cat-file", "-e", f"{pinned}^{{commit}}").returncode:
        todo.append(f"commit {pinned} not in this clone; a withdrawn claim is pinned to it. "
                    "Clone main with full history (no --depth)")
    else:
        ok.append(f"pinned history present ({pinned})")

    print("\n".join(["  ok   " + x for x in ok] + ["  TODO " + x for x in todo]))
    print(f"\n{len(ok)} ready, {len(todo)} outstanding")
    if not todo:
        print("Next: cd scripts && python collect_evidence.py && python validate_evidence.py")
    return 1 if todo else 0


if __name__ == "__main__":
    sys.exit(main())
