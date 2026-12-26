"""Europe PMC REST search, references and citations."""
from pathlib import Path
from urllib.parse import quote

from ..contracts import Paper, SourceUnavailable
from .http import clean, doi, get_json, papers, records

_BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest"


def _parse(row):
    src, ident = row.get("source"), row.get("id")
    types = ((row.get("pubTypeList") or {}).get("pubType")
             or row.get("pubType") or row.get("citationType") or [])
    if isinstance(types, str):
        types = [types]
    types = [t.lower() for t in types]
    authors = []
    for a in (row.get("authorList") or {}).get("author") or []:
        name = ", ".join(filter(None, [a.get("lastName"), a.get("firstName") or a.get("initials")]))
        name = name or a.get("collectiveName") or a.get("fullName")
        if name:
            authors.append(name)
    if not authors and row.get("authorString"):
        authors = [s.strip() for s in row["authorString"].rstrip(".").split(",") if s.strip()]
    journal = (row.get("journalInfo") or {}).get("journal") or {}
    return Paper(
        source="europepmc", source_id=f"{src}:{ident}" if src and ident else ident or "",
        title=clean(row.get("title")), doi=doi(row.get("doi")),
        pmid=row.get("pmid") or (ident if src == "MED" else "") or "",
        authors=authors, venue=journal.get("title") or row.get("journalTitle") or row.get("journalAbbreviation") or "",
        year=row.get("pubYear") or None, abstract=clean(row.get("abstractText")),
        cited_by_count=row.get("citedByCount"),
        is_retracted=True if "retracted publication" in types else row.get("isRetracted"),
        is_preprint=True if src == "PPR" or "preprint" in types else None,
        url=row.get("url") or "",
    )


class EuropePMC:
    name = "europepmc"

    def __init__(self, cache_dir: Path | None = None):
        self.cache_dir = cache_dir

    def search(self, query: str, limit: int = 25) -> list[Paper]:
        if limit <= 0:
            return []
        data = get_json(f"{_BASE}/search", dict(query=query, format="json", resultType="core",
                                               pageSize=min(limit, 1000)), self.cache_dir)
        if data.get("hitCount") == 0:
            return []
        return papers(records(data, "resultList", "result"), _parse, limit)

    def _links(self, paper, endpoint, limit):
        if limit <= 0:
            return []
        if paper.pmid:
            src, ident = "MED", paper.pmid
        elif paper.source == self.name and ":" in paper.source_id:
            src, ident = paper.source_id.split(":", 1)
        elif paper.doi:
            target = doi(paper.doi)
            matches = self.search(f'DOI:"{target}"', 1)
            if not matches or matches[0].doi != target:
                return []
            if ":" not in matches[0].source_id:
                raise SourceUnavailable("Europe PMC lookup missing identifier")
            src, ident = matches[0].source_id.split(":", 1)
        else:
            return []
        url = f"{_BASE}/{quote(src, safe='')}/{quote(ident, safe='')}/{endpoint}"
        data = get_json(url, dict(format="json", pageSize=min(limit, 1000)), self.cache_dir)
        key = endpoint[:-1]
        if data.get("hitCount") == 0:
            return []
        return papers(records(data, key + "List", key), _parse, limit)

    def references(self, paper: Paper, limit: int = 50) -> list[Paper]:
        return self._links(paper, "references", limit)

    def cited_by(self, paper: Paper, limit: int = 50) -> list[Paper]:
        return self._links(paper, "citations", limit)
