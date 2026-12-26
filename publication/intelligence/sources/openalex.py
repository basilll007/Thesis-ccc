"""OpenAlex basic, keyless queries. No cursor paging."""
from pathlib import Path
from urllib.parse import quote

from ..contracts import Paper, SourceUnavailable
from .http import clean, doi, get_json, papers, records

_BASE = "https://api.openalex.org/works"


def _abstract(index):
    words = [(pos, token) for token, positions in (index or {}).items() for pos in positions]
    return clean(" ".join(token for _, token in sorted(words)))


def _parse(row):
    loc = row.get("primary_location") or {}
    ids = row.get("ids") or {}
    names = [(a.get("author") or {}).get("display_name") or a.get("raw_author_name")
             for a in row.get("authorships") or []]
    return Paper(
        source="openalex", source_id=(row.get("id") or "").rsplit("/", 1)[-1],
        title=clean(row.get("title") or row.get("display_name")),
        doi=doi(row.get("doi") or ids.get("doi")),
        pmid=(ids.get("pmid") or "").rstrip("/").rsplit("/", 1)[-1],
        authors=[name for name in names if name], year=row.get("publication_year"),
        venue=(loc.get("source") or {}).get("display_name") or "",
        abstract=_abstract(row.get("abstract_inverted_index")),
        cited_by_count=row.get("cited_by_count"), is_retracted=row.get("is_retracted"),
        is_preprint=True if row.get("type") == "preprint" else None,
        url=loc.get("landing_page_url") or "",
    )


class OpenAlex:
    name = "openalex"

    def __init__(self, cache_dir: Path | None = None):
        self.cache_dir = cache_dir

    def _list(self, limit, **params):
        if limit <= 0:
            return []
        data = get_json(_BASE, {**params, "per_page": min(100, limit)}, self.cache_dir)
        return papers(records(data, "results"), _parse, limit)

    def search(self, query: str, limit: int = 25) -> list[Paper]:
        return self._list(limit, search=query)

    def _work(self, paper):
        if paper.source == self.name and paper.source_id:
            key = quote(paper.source_id.rsplit("/", 1)[-1], safe="")
        elif paper.doi:
            key = "https://doi.org/" + quote(doi(paper.doi))
        elif paper.pmid:
            key = "pmid:" + quote(paper.pmid, safe="")
        else:
            return None
        data = get_json(f"{_BASE}/{key}", {}, self.cache_dir, missing_ok=True)
        if data is not None and not isinstance(data.get("id"), str):
            raise SourceUnavailable("OpenAlex lookup missing identifier")
        return data

    def references(self, paper: Paper, limit: int = 50) -> list[Paper]:
        work = self._work(paper) if limit > 0 else None
        if work is None:
            return []
        ids = [ref.rsplit("/", 1)[-1] for ref in records(work, "referenced_works")
               if isinstance(ref, str) and ref][:min(limit, 100)]
        return self._list(limit, filter="openalex_id:" + "|".join(ids)) if ids else []

    def cited_by(self, paper: Paper, limit: int = 50) -> list[Paper]:
        if limit <= 0:
            return []
        if paper.source == self.name and paper.source_id:
            ident = paper.source_id
        else:
            work = self._work(paper)
            if work is None:
                return []
            ident = work["id"]
        return self._list(limit, filter="cites:" + ident.rsplit("/", 1)[-1])
