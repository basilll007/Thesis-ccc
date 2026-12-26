"""Package a compiled manuscript run into a clean, validated Overleaf-ready .zip archive.

Archive contents:
  main.tex                 (Overleaf entry point with embedded figures, relative paths)
  manuscript_plos.tex      (PLOS editorial upload version without \\includegraphics)
  references.bib           (verified Crossref/Europe PMC bibliography only)
  plos2025.bst             (PLOS v3.8 BibTeX style)
  figures/<name>           (every referenced figure, verified present)
  compile_preview.pdf      (local TinyTeX PDF proof, if built)
  README_OVERLEAF.md       (upload steps + remaining [PENDING] author checklist)
  quality_report.json      (anti-slop score, guard results, claims coverage, cost ledger)
  mind_map.md              (project mind map snapshot used by the multi-agent studio)

Validates that every \\includegraphics, \\bibliography, and \\bibliographystyle target
resolves inside the archive before reporting success.
"""
from __future__ import annotations

import argparse
import json
import re
import shutil
import tempfile
import zipfile
from pathlib import Path


def _build_readme(run_id: str, tex: str, report: dict) -> str:
    pending = sorted(set(re.findall(r"\[PENDING[^\]]*\]", tex)))
    lines = [
        f"# Overleaf Manuscript Package — `{run_id}`",
        "",
        "## How to open in Overleaf",
        "1. Upload this `.zip` directly via **New Project → Upload Project** on Overleaf.",
        "2. Set compiler to **pdfLaTeX** and Main document to **`main.tex`**.",
        "3. Compile — all figures (`figures/`), `references.bib`, and `plos2025.bst` are included.",
        "4. For PLOS Computational Biology editorial submission, upload `manuscript_plos.tex` separately alongside the figure files.",
        "",
        "## Automated Quality Snapshot",
        f"- **Human-scientific prose score (anti-slop):** {report.get('anti_slop', {}).get('human_scientific_score', 'n/a')}/100",
        f"- **AI cliché hits:** {report.get('anti_slop', {}).get('n_cliche_hits', 'n/a')}",
        f"- **Traceability / guard failures:** {len(report.get('check_failures', []))}",
        f"- **Open items for human authors:** {len(report.get('check_open', []))}",
        "",
        "## Remaining Author Action Items (`[PENDING ...]`) ",
    ]
    if pending:
        for p in pending:
            lines.append(f"- `{p}`")
    else:
        lines.append("- None detected.")
    lines += [
        "",
        "## Disclosure Reminder",
        "Verify all citations, author names, affiliations, ethics statements, funding, and data/code DOIs before submitting.",
    ]
    return "\n".join(lines).strip() + "\n"


def package_overleaf(run_dir: Path, out_zip: Path | None = None) -> dict:
    ms_dir = run_dir / "manuscript"
    tex_path = ms_dir / "manuscript.tex"
    plos_path = ms_dir / "manuscript_plos.tex"
    if not tex_path.exists():
        raise FileNotFoundError(f"Missing manuscript.tex in {ms_dir}")

    tex = tex_path.read_text(encoding="utf-8")
    run_id = run_dir.name
    zip_path = out_zip or (run_dir / f"overleaf_manuscript_{run_id}.zip")

    report_path = run_dir / "quality_report.json"
    report = json.loads(report_path.read_text(encoding="utf-8")) if report_path.exists() else {}

    with tempfile.TemporaryDirectory() as td:
        stage = Path(td)
        shutil.copy2(tex_path, stage / "main.tex")
        if plos_path.exists():
            shutil.copy2(plos_path, stage / "manuscript_plos.tex")
        for f in ("references.bib", "plos2025.bst"):
            src = ms_dir / f
            if src.exists():
                shutil.copy2(src, stage / f)
        pdf = ms_dir / "manuscript.pdf"
        if pdf.exists():
            shutil.copy2(pdf, stage / "compile_preview.pdf")

        # Copy referenced figures (and keep figures/ tidy)
        fig_refs = sorted(set(re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}", tex)))
        missing_files = []
        for g in fig_refs:
            src = ms_dir / g
            if src.exists():
                dst = stage / g
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, dst)
            else:
                missing_files.append(g)

        if report_path.exists():
            shutil.copy2(report_path, stage / "quality_report.json")
        mm_md = run_dir / "inputs" / "project_mind_map.md"
        if mm_md.exists():
            shutil.copy2(mm_md, stage / "mind_map.md")

        (stage / "README_OVERLEAF.md").write_text(_build_readme(run_id, tex, report), encoding="utf-8")

        # Validate internal archive references
        for bib in re.findall(r"\\bibliography\{([^}]*)\}", tex):
            for b in bib.split(","):
                name = b.strip()
                if not name.endswith(".bib"):
                    name += ".bib"
                if not (stage / name).exists():
                    missing_files.append(name)
        for bst in re.findall(r"\\bibliographystyle\{([^}]*)\}", tex):
            name = bst.strip()
            if not name.endswith(".bst"):
                name += ".bst"
            if not (stage / name).exists():
                missing_files.append(name)

        zip_path.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for p in sorted(stage.rglob("*")):
                if p.is_file():
                    zf.write(p, arcname=p.relative_to(stage).as_posix())

    return {
        "zip_path": str(zip_path),
        "size_bytes": zip_path.stat().st_size,
        "n_figures_included": len(fig_refs) - sum(1 for m in missing_files if m.startswith("figures/")),
        "missing_files": missing_files,
        "valid": len(missing_files) == 0,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args()
    res = package_overleaf(a.run_dir.resolve(), a.out.resolve() if a.out else None)
    print(json.dumps(res, indent=2))
    if not res["valid"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
