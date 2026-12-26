# Setup

Everything lives under `publication/`. No thesis environment is modified.
All work is on `main`; nothing here depends on a branch, and historical artifacts are
referenced by immutable commit SHA, which a fresh clone of `main` contains.

## Moving to another machine

```
git clone https://github.com/basilll007/Thesis-ccc.git
cd Thesis-ccc
conda create -y -n paper_orchestra python=3.11 && conda activate paper_orchestra
python publication/scripts/bootstrap.py          # clones the pinned PaperOrchestra, installs deps
python publication/scripts/bootstrap.py --check  # report only, change nothing
```
`bootstrap.py` deliberately does not install TeX (step 3 below) and never touches credentials.
Re-create `.env` by hand on each machine: secrets are not in git and must never be.
Then verify with `cd publication/scripts && python collect_evidence.py && python validate_evidence.py`.

## 1. External checkout (git-ignored)
```
git clone https://github.com/google-research/paper-orchestra publication/paper-orchestra
git -C publication/paper-orchestra checkout 93a0d18f4d099aacf786c329e274f2c50777243f
```
It is deliberately not a submodule: it is a pinned third-party dependency, not part of this work. Its Apache-2.0 LICENSE stays as distributed. The preflight check fails if the commit differs or the tree is dirty.

## 2. Python environment
```
conda create -y -n paper_orchestra python=3.11
conda activate paper_orchestra
pip install -r publication/paper-orchestra/requirements.txt
pip install pyyaml pytest requests
```
`requirements-lock.txt` records the exact versions used.

## 3. LaTeX (project-local)
Install TinyTeX into `publication/tools/TinyTeX`, then:
```
tlmgr update --self
tlmgr install changepage marvosym cite lineno microtype lastpage epstopdf-pkg caption fancyhdr colortbl grfext multirow setspace tabularx
```
Nothing is added to the system PATH; the scripts call the binaries by path.

## 4. Models

`config/prices.yaml` records every usable model with its verified price; the launcher refuses any
model not listed there, which is what makes the spend cap trustworthy. Current defaults:

| Profile | Writer | Critic |
|---|---|---|
| `manuscript` | `gemini-4-carbon` (most capable reasoning model) | `gemini-helium` (newest) |
| `development` | `gemini-3.5-flash-lite` | `gemini-3.5-flash-lite` |

The critic is deliberately a different model from the writer, so the check is not the writer marking
its own work. Prefer stable models over `-preview` ones: a preview model can be withdrawn mid-project,
which would make a run impossible to reproduce. Prices were read from Google's pricing page on
2026-12-25 and should be re-checked before a large run.

## 5. API key (only for a paid run)
Copy `.env.example` to `publication/.env`, which is git-ignored, and paste your key into the file. Never paste a key into a chat or a command line. Leave `GEMINI_PAID_TIER_CONFIRMED=no` unless the key's project has billing enabled: on the free tier Google may use prompts to improve its products and human reviewers may read them, which is incompatible with unpublished manuscript text.

## 6. Checks
```
cd publication/scripts
python validate_references.py          # network
python collect_evidence.py
python validate_evidence.py
cd .. && python -X utf8 -m pytest tests -q
```
