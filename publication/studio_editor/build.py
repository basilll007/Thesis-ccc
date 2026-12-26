"""Local PLOS preview in a disposable directory, with one deadline for all passes."""
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4

PUB = Path(__file__).resolve().parents[1]
TIMEOUT = 60
# Import the pipeline in a separate interpreter so its script imports and cwd
# cannot alter the FastAPI process. compile_tex sets openin/out_any and disables shell escape.
_DRIVER = """
import sys, resource
from pathlib import Path
resource.setrlimit(resource.RLIMIT_FSIZE, (67108864, 67108864))
sys.path.insert(0, sys.argv[1])
from run_manuscript import compile_tex
built, errors = compile_tex(Path.cwd(), 'manuscript')
sys.exit(0 if built else 1)
"""


def copy_assets(ms, work):
    for name in ("plos2025.bst", "references.bib"):
        src = ms / name
        if src.is_symlink():
            raise ValueError("Linked bibliography files are unsupported.")
        if src.is_file():
            shutil.copyfile(src, work / name)
    if not (work / "plos2025.bst").exists():
        shutil.copyfile(PUB / "templates/plos/plos2025.bst", work / "plos2025.bst")
    figures = ms / "figures"
    if figures.is_symlink():
        raise ValueError("Linked figure directories are unsupported.")
    for src in figures.rglob("*"):
        if src.is_symlink():
            raise ValueError("Linked figures are unsupported.")
        if src.is_file() and src.suffix.lower() in {".png", ".jpg", ".jpeg", ".pdf"}:
            dst = work / src.relative_to(ms)
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dst)


def preview(ms, folder, tex, url):
    start = time.monotonic()
    errors = []
    log = ""
    pdf_url = None
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        try:
            copy_assets(ms, work)
            (work / "manuscript.tex").write_text(tex, encoding="utf8")
            env = {k: os.environ[k] for k in ("PATH", "LANG", "HOME") if k in os.environ}
            with (work / "driver.txt").open("wb") as output:
                proc = subprocess.Popen(
                    [sys.executable, "-I", "-c", _DRIVER, str(PUB / "scripts")],
                    cwd=work, env=env, stdin=subprocess.DEVNULL, stdout=output,
                    stderr=subprocess.STDOUT, start_new_session=True,
                )
                try:
                    proc.wait(timeout=TIMEOUT)
                except subprocess.TimeoutExpired:
                    try:
                        os.killpg(proc.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    proc.wait()
                    errors.append(f"Compilation exceeded {TIMEOUT} seconds.")
            for name in ("driver.txt", "manuscript.log", "manuscript.blg"):
                path = work / name
                if path.is_file():
                    with path.open("rb") as stream:
                        log += stream.read(128_000).decode("utf8", "replace") + "\n"
            errors.extend(re.findall(r"(?m)^! .*", log))
            pdf = work / "manuscript.pdf"
            if not errors and (proc.returncode or not pdf.is_file()):
                errors.append("No PDF produced. Check the TeX installation and log.")
            if not errors:
                build = uuid4().hex
                shutil.copyfile(pdf, folder / f"{build}.pdf")
                pdf_url = f"{url}?build={build}"
        except (OSError, ValueError) as exc:
            errors.append(str(exc))
    return dict(ok=not errors, pdfUrl=pdf_url, log=log, errors=errors,
                warnings=re.findall(r"(?im)^.*warning.*$", log),
                compiledAt=datetime.now(timezone.utc).isoformat(),
                durationMs=round((time.monotonic() - start) * 1000))
