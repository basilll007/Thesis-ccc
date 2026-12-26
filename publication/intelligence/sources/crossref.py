"""Crossref public REST metadata and deposited references."""
from pathlib import Path
from urllib.parse import quote

from ..contracts import Paper, SourceUnavailable
from .http import clean, doi, get_json, papers, records

_BASE = "https://api.crossref.org/works"


def _first(values):
    if not values:
        return ""
    if not isinstance(values, list):
        raise ValueError("Expected a list of titles")
    return clean(values[0])


def _parse(row):
    ident = doi(row.get("DOI"))
    date = row.get("published") or row.get("issued") or {}
    parts = date.get("date-parts") or []
    authors = []
    for a in row.get("author") or []:
        name = ", ".join(filter(None, [a.get("family"), a.get("given")])) or a.get("name")
        if name:
            authors.append(name)
    retracted = any(u.get("type") == "retraction" for u in row.get("updated-by") or [])
    return Paper(
        source="crossref", source_id=ident, doi=ident, title=_first(row.get("title")),
        authors=authors, year=parts[0][0] if parts and parts[0] else None,
        venue=_first(row.get("container-title")), abstract=clean(row.get("abstract")),
        cited_by_count=row.get("is-referenced-by-count"),
        is_preprint=True if row.get("subtype") == "preprint" else None,
        is_retracted=True if retracted else None, url=row.get("URL") or "",
    )


def _reference(row):
    ident = doi(row.get("DOI"))
    return Paper(source="crossref", source_id=ident, doi=ident,
                 title=clean(row.get("article-title") or row.get("volume-title")),
                 authors=[row["author"]] if row.get("author") else [],
                 year=row.get("year") or None, venue=row.get("journal-title") or "")


class Crossref:
    name = "crossref"

    def __init__(self, cache_dir: Path | None = None):
        self.cache_dir = cache_dir

    def search(self, query: str, limit: int = 25) -> list[Paper]:
        if limit <= 0:
            return []
        data = get_json(_BASE, dict(query=query, rows=min(limit, 1000)), self.cache_dir)
        return papers(records(data, "message", "items"), _parse, limit)

    def references(self, paper: Paper, limit: int = 50) -> list[Paper]:
        ident = doi(paper.doi or (paper.source_id if paper.source == self.name else ""))
        if limit <= 0 or not ident:
            return []
        data = get_json(f"{_BASE}/{quote(ident)}", {}, self.cache_dir, missing_ok=True)
        if data is None:
            return []
        work = data.get("message")
        if not isinstance(work, dict) or not ("DOI" in work or "reference" in work):
            raise SourceUnavailable("Malformed Crossref work")
        if "reference" not in work:
            return []
        return papers(records(work, "reference"), _reference, limit)

    def cited_by(self, paper: Paper, limit: int = 50) -> list[Paper]:
        """Public REST provides counts only. Citing works require member access."""
        return []
