"""Verify the curated reference list against Crossref and Europe PMC.

Input : literature/curated_references.csv (human-editable; DOI + expected author/title)
Output: evidence/reference_registry.csv   (one row per reference, with verification status)
        literature/verified_references.bib (VERIFIED rows only)
        literature/reference_details.json  (metadata + abstract, used by the writing adapter)

A reference is VERIFIED only if the DOI resolves, the title fragment and first author match,
and neither source records a retraction. Nothing is ever filled in from memory.

  python validate_references.py            # query the services
  python validate_references.py --offline  # re-check the stored registry only
"""
import argparse, csv, datetime as dt, html, json, re, sys, time, unicodedata
from concurrent.futures import ThreadPoolExecutor
import requests
from common import PUB, write_csv

CUR = PUB / "literature/curated_references.csv"
REG = PUB / "evidence/reference_registry.csv"
BIB = PUB / "literature/verified_references.bib"
DET = PUB / "literature/reference_details.json"
UA = {"User-Agent": "reference-validator/1.0"}  # generic on purpose: no personal contact details


def norm(s):
    s = unicodedata.normalize("NFKD", re.sub("[\u2010-\u2015]", "-", html.unescape(s or ""))).encode("ascii", "ignore").decode()
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def get(url, **params):
    for i in range(4):
        try:
            r = requests.get(url, params=params, headers=UA, timeout=25)
            if r.status_code == 200:
                return r.json()
            if r.status_code == 404:
                return None
        except (requests.RequestException, ValueError):
            pass
        time.sleep(1.5 * 2 ** i)
    raise RuntimeError(f"service unavailable: {url}")


def check(row):
    out = dict(row, title="", authors="", year="", venue="", volume="", issue="", pages="", pmid="",
               publication_status="", retraction_status="", status="", problems="",
               checked_on=dt.date.today().isoformat())
    detail, problems = {}, []
    try:
        m = get("https://api.crossref.org/works/" + row["doi"])
        e = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                query=f'DOI:"{row["doi"]}"', format="json", resultType="core")
    except RuntimeError as ex:
        return dict(out, status="UNCHECKED", problems=str(ex)), {}
    if not m:
        return dict(out, status="FAILED", problems="DOI not found in Crossref"), {}
    m = m["message"]
    hit = next((h for h in (e or {}).get("resultList", {}).get("result", [])
                if (h.get("doi") or "").lower() == row["doi"].lower()), {})
    title = html.unescape(re.sub(r"<[^>]+>", "", " ".join((m.get("title") or [""])[0].split())))
    authors = [f'{a.get("family", a.get("name", ""))}, {a.get("given", "")}'.strip(", ")
               for a in m.get("author", [])]
    year = (m.get("published") or m.get("issued") or {}).get("date-parts", [[None]])[0][0]
    if norm(row["expected_title_fragment"]) not in norm(title):
        problems.append("title mismatch")
    if row["expected_first_author"] and (not authors or norm(row["expected_first_author"]) not in norm(authors[0])):
        problems.append("first author mismatch")
    if not authors or not year:
        problems.append("incomplete metadata")
    notices = [u.get("type", "") for u in m.get("updated-by", [])]
    types = (hit.get("pubTypeList") or {}).get("pubType", [])
    types = [types] if isinstance(types, str) else types
    if "retraction" in notices or any("retracted" in t.lower() for t in types) or title.upper().startswith("RETRACTED"):
        problems.append("RETRACTED")
    detail = {"abstract": html.unescape(re.sub(r"<[^>]+>", " ", hit.get("abstractText", ""))).strip()}
    out.update(title=title, authors="; ".join(authors), year=year or "",
               venue=(m.get("container-title") or [""])[0], volume=m.get("volume", ""), issue=m.get("issue", ""),
               pages=m.get("page") or m.get("article-number", ""), pmid=hit.get("pmid", ""),
               publication_status="preprint" if m.get("type") == "posted-content" else "peer-reviewed venue",
               retraction_status=";".join(sorted(set(notices))) or "no notice recorded",
               status="FAILED" if problems else "VERIFIED", problems="; ".join(problems))
    return out, detail


def bibtex(r):
    esc = lambda s: re.sub(r"([&%#_])", r"\\\1", str(s))
    f = [("author", " and ".join(r["authors"].split("; "))), ("title", "{" + r["title"] + "}"),
         ("journal", r["venue"]), ("year", r["year"]), ("volume", r["volume"]), ("number", r["issue"]),
         ("pages", r["pages"]), ("doi", r["doi"])]
    return "@article{%s,\n%s\n}" % (r["key"], ",\n".join(f"  {k} = {{{esc(v)}}}" for k, v in f if v))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--offline", action="store_true")
    if ap.parse_args().offline:
        rows = list(csv.DictReader(open(REG, encoding="utf-8")))
    else:
        cur = list(csv.DictReader(open(CUR, encoding="utf-8")))
        with ThreadPoolExecutor(4) as ex:
            res = list(ex.map(check, cur))
        rows = [r for r, _ in res]
        write_csv(REG, rows)
        ok = [r for r in rows if r["status"] == "VERIFIED"]
        BIB.write_text("\n\n".join(map(bibtex, ok)) + "\n", encoding="utf-8")
        DET.write_text(json.dumps({r["key"]: dict(r, **d) for r, d in res if r["status"] == "VERIFIED"},
                                  indent=1, ensure_ascii=False), encoding="utf-8")
    bad = [r for r in rows if r["status"] != "VERIFIED"]
    for r in rows:
        print(f'{r["status"]:9} {r["key"]:18} {str(r["year"]):5} {r["title"][:70]}  {r["problems"]}')
    print(f"{len(rows) - len(bad)}/{len(rows)} verified")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
