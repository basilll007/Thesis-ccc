# Setup

Everything lives under `publication/`. No thesis environment is modified.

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

## 4. API key (only for a paid run)
Copy `.env.example` to `publication/.env`, which is git-ignored, and paste your key into the file. Never paste a key into a chat or a command line. Leave `GEMINI_PAID_TIER_CONFIRMED=no` unless the key's project has billing enabled: on the free tier Google may use prompts to improve its products and human reviewers may read them, which is incompatible with unpublished manuscript text.

## 5. Checks
```
cd publication/scripts
python validate_references.py          # network
python collect_evidence.py
python validate_evidence.py
cd .. && python -X utf8 -m pytest tests -q
```
