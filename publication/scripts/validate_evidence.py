"""Re-derive every claim from its artifact and compare with the stored matrix.

  python validate_evidence.py                                  # exit 1 on any mismatch
  python validate_evidence.py --approve C01 C02 --by "Name"    # an AUTHOR records approval
Approval is tied to the exact claim wording and numbers; if either changes it lapses.
"""
import argparse, csv, datetime as dt, re, sys
from claims import CLAIMS
from collect_evidence import APPROVALS, EV, RAW, build_rows
from common import PUB, REPO, sha256

PLACEHOLDER = re.compile(r"\[PENDING[ :][^\]]+\]")


def problems():
    p = []
    stored = {r["claim_id"]: r for r in csv.DictReader(open(EV / "claims_evidence_matrix.csv", encoding="utf-8"))}
    for r in build_rows():
        s = stored.pop(r["claim_id"], None)
        if not s:
            p.append(f'{r["claim_id"]}: not in stored matrix; rerun collect_evidence.py')
        elif s["claim_text"] != r["claim_text"]:
            p.append(f'{r["claim_id"]}: value or wording changed since collection')
        if r["manuscript_use"] != "exclude":
            if r["verification_status"] != "VERIFIED":
                p.append(f'{r["claim_id"]}: usable claim is {r["verification_status"]}')
            if r["git_commit"] == "UNTRACKED" or "+modified" in r["git_commit"]:
                p.append(f'{r["claim_id"]}: artifact is not committed ({r["git_commit"]})')
        if ":" not in r["producing_script"] and not (REPO / r["producing_script"]).exists():
            p.append(f'{r["claim_id"]}: producing script missing: {r["producing_script"]}')
    p += [f"{k}: in matrix but no longer defined" for k in stored]
    for f in csv.DictReader(open(EV / "figure_manifest.csv", encoding="utf-8")):
        if sha256((REPO / f["original_path"]).read_bytes()) != f["sha256"]:
            p.append(f'{f["figure_id"]}: source figure changed since collection')
        if f["use"] == "main" and f["git_commit"] == "UNTRACKED":
            p.append(f'{f["figure_id"]}: figure is not committed')
    return p


def placeholders():
    return [(f.name, m) for f in sorted(RAW.glob("*.md")) if f.name != "experimental_log.md"
            for m in PLACEHOLDER.findall(f.read_text(encoding="utf-8"))]


def unapproved():
    return [r["claim_id"] for r in csv.DictReader(open(EV / "claims_evidence_matrix.csv", encoding="utf-8"))
            if r["manuscript_use"] != "exclude" and r["author_approval"] != "APPROVED"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--approve", nargs="+")
    ap.add_argument("--by")
    a = ap.parse_args()
    if a.approve:
        if not a.by:
            sys.exit("--by NAME is required: approval must be attributable to an author")
        cur = {r["claim_id"]: r for r in build_rows()}
        with open(APPROVALS, "a", newline="", encoding="utf-8") as f:
            for c in a.approve:
                print(f'{c}: {cur[c]["claim_text"]}')
                csv.writer(f).writerow([c, cur[c]["text_sha256"], a.by, dt.date.today().isoformat()])
        print("Recorded. Rerun collect_evidence.py.")
        return 0
    p = problems()
    print("\n".join("FAIL " + x for x in p) or f"PASS all {len(CLAIMS)} claims reproduce from their artifacts")
    print(f"placeholders in raw materials: {len(placeholders())}; usable claims awaiting author approval: {len(unapproved())}")
    return 1 if p else 0


if __name__ == "__main__":
    sys.exit(main())
