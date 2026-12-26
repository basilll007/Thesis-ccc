# Installation and validation report (2026-12-25)

| Component | Version / identifier | Check | Result |
|---|---|---|---|
| PaperOrchestra | commit `93a0d18f4d099aacf786c329e274f2c50777243f`, Apache-2.0 | `paper_writing_cli.py --help` | exit 0 |
| Python environment | conda `paper_orchestra`, Python 3.11.18, 86 packages | `pip check` | no broken requirements |
| LaTeX | TinyTeX v2026.12, pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026), project-local in `publication/tools/` | compile the official PLOS template | 5-page PDF, bibtex clean |
| PLOS template | v3.8 (Apr 2026), zip sha256 `ea3a8a0f...a9b60` | adapted copy compiles | PDF built |
| References | 22 curated | Crossref + Europe PMC | 22/22 verified, no retractions |
| Evidence layer | 18 claims, 7 figures | `validate_evidence.py` | all 18 reproduce from artifacts |
| Offline pipeline | stub backend | `pytest tests` | 10 passed |
| Gemini API | - | key present? | not configured; no paid call made |

Installing LaTeX needed two fixes: `tlmgr update --self` before any package install, and resolving `changepage`, `colortbl`, `grfext` and relatives by searching the package index.

The thesis environments were not modified: `paper_orchestra` is a separate conda environment, TinyTeX is project-local and not on the system PATH, and no file outside `publication/` was changed.
