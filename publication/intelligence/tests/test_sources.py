"""Offline checks with abbreviated records from the live search and DOI checks."""
import os
from concurrent.futures import ThreadPoolExecutor
from unittest.mock import Mock

import pytest
import requests

from intelligence.contracts import LiteratureSource, Paper, SourceUnavailable
from intelligence.sources import Crossref, EuropePMC, OpenAlex, default_sources, http

DOI = "10.1038/s41588-025-02497-4"
SEED = Paper(title="", source="", doi=DOI)
MED = {
    "id": "41559218", "source": "MED", "doi": DOI, "pubYear": "2026",
    "title": "Impact and correction of segmentation errors in spatial transcriptomics.",
    "authorList": {"author": [{"lastName": "Mitchel", "firstName": "Jonathan"}]},
    "citedByCount": 64,
}
WORK = {
    "id": "https://openalex.org/W7225377494",
    "doi": "https://doi.org/10.64898/2026.11.04.764463",
    "title": "DisCell: Separating Spillover from Niche Response in Spatial Transcriptomics",
    "publication_year": 2026,
    "abstract_inverted_index": {"at": [2, 185], "transcriptomics": [1], "Spatial": [0]},
}
CR = {
    "DOI": "10.64898/2026.11.04.764463", "title": [WORK["title"]],
    "is-referenced-by-count": 0, "author": [{"given": "Ricky", "family": "Molén"}],
}


def response(data, status=200, **headers):
    result = Mock(status_code=status, headers=headers)
    result.json.return_value = data
    return result


@pytest.fixture(autouse=True)
def get(monkeypatch):
    mock = Mock(side_effect=AssertionError("unexpected GET"))
    monkeypatch.setattr(http.requests, "get", mock)
    monkeypatch.setattr(http, "_last", {})
    monkeypatch.setattr(http, "time", Mock(monotonic=Mock(return_value=100), time=http.time.time))
    return mock


def test_sources():
    sources = default_sources()
    assert [s.name for s in sources] == ["europepmc", "openalex", "crossref"]
    assert all(isinstance(s, LiteratureSource) for s in sources)


def test_europepmc(get):
    row = dict(MED, abstractText="<p>A &amp; B</p>", pubTypeList={"pubType": ["Retracted Publication"]})
    get.side_effect = [
        response({"resultList": {"result": [None, {"title": 3}, row]}}),
        response({"resultList": {"result": [MED]}}),
        response({"referenceList": {"reference": [{"source": "MED", "id": "36690742",
                  "journalAbbreviation": "Nat Methods", "pubYear": 2023}]}}),
        response({"citationList": {"citation": [{"source": "PPR", "id": "PPR1379160"}]}}),
    ]
    source = EuropePMC()
    paper, = source.search("test")
    assert (paper.pmid, paper.year, paper.cited_by_count) == ("41559218", 2026, 64)
    assert paper.authors == ["Mitchel, Jonathan"]
    assert paper.abstract == "A & B" and paper.is_retracted is True
    ref, = source.references(SEED)
    assert ref.venue == "Nat Methods" and ref.pmid == "36690742" and not ref.doi
    assert source.cited_by(paper)[0].is_preprint is True
    assert get.call_args.args[0].endswith("/MED/41559218/citations")


def test_openalex(get):
    row = dict(WORK, doi="HTTPS://DX.DOI.ORG/10.1234/AbC", is_retracted=False,
               ids={"pmid": "https://pubmed.ncbi.nlm.nih.gov/41559218/"})
    get.side_effect = [
        response({"results": [{}, dict(row, publication_year="broken"), row]}),
        response(dict(WORK, referenced_works=["https://openalex.org/W1522301498"])),
        response({"results": [{"title": "Adam: A Method for Stochastic Optimization"}]}),
        response({"results": []}),
    ]
    source = OpenAlex()
    paper, = source.search("test")
    assert paper.abstract == "Spatial transcriptomics at at"
    assert paper.doi == "10.1234/abc" and paper.pmid == "41559218"
    assert paper.is_retracted is False and paper.is_preprint is None
    assert source.references(paper)[0].title.startswith("Adam")
    assert get.call_args.kwargs["params"]["filter"] == "openalex_id:W1522301498"
    assert source.cited_by(paper) == []
    assert get.call_args.kwargs["params"]["filter"] == "cites:W7225377494"


def test_crossref(get):
    row = dict(CR, title=["<i>DisCell</i>"], abstract="<jats:p>A</jats:p><jats:p>B</jats:p>",
               published={"date-parts": [[2026]]}, **{"updated-by": [{"type": "retraction"}]})
    get.side_effect = [
        response({"message": {"items": [None, {"title": "wrong shape"}, row]}}),
        response({"message": {"reference": [{"DOI": "10.1038/s41587-021-01182-1",
                  "author": "G Palla", "year": "2022", "journal-title": "Nat. Biotechnol."}]}}),
    ]
    source = Crossref()
    paper, = source.search("test")
    assert paper.title == "DisCell" and paper.abstract == "A B"
    assert paper.authors == ["Molén, Ricky"] and paper.year == 2026
    assert paper.is_retracted is True and paper.cited_by_count == 0
    ref, = source.references(SEED)
    assert ref.year == 2022 and ref.title == "" and ref.is_retracted is None
    assert source.cited_by(SEED) == []


def test_retry(get):
    get.side_effect = [response({}, 429, **{"Retry-After": "60"}), response({"results": []})]
    assert OpenAlex().search("test") == []
    http.time.sleep.assert_any_call(30)
    assert get.call_count == 2
    assert get.call_args.kwargs["headers"] == {"User-Agent": "reference-validator/1.0"}
    assert get.call_args.kwargs["timeout"] == 20


@pytest.mark.parametrize("error", [response({}, 503), response({}, 429), requests.Timeout("private")])
def test_outage(get, error):
    get.side_effect = [error] * 3
    with pytest.raises(SourceUnavailable) as exc:
        EuropePMC().search("private")
    assert "private" not in str(exc.value)
    assert get.call_count == 3


def test_bad_json(get):
    bad = response(None)
    bad.json.side_effect = ValueError("private")
    get.side_effect = [bad] * 3
    with pytest.raises(SourceUnavailable):
        Crossref().search("test")


def test_empty_and_not_found(get):
    get.side_effect = [response({"hitCount": 0}), response({}, 404), response({}, 404)]
    assert EuropePMC().search("test") == []
    assert Crossref().references(SEED) == []
    with pytest.raises(SourceUnavailable):
        Crossref().search("test")


@pytest.mark.parametrize("source", default_sources())
def test_missing_envelope_is_not_empty(get, source):
    get.side_effect = [response({"error": "failed"})]
    with pytest.raises(SourceUnavailable):
        source.search("test")


def test_cache(get, tmp_path):
    get.side_effect = [response({"results": []}), response({"results": [WORK]})]
    url = "https://api.openalex.org/works"
    http.get_json(url, {"per_page": 25, "search": "test"}, tmp_path)
    source = OpenAlex(tmp_path)
    assert source.search("test") == []
    assert get.call_count == 1
    path, = tmp_path.iterdir()
    os.utime(path, (0, 0))
    assert source.search("test")[0].title == WORK["title"]
    assert get.call_count == 2


def test_shared_rate_limit(get):
    now = [100.0]
    http.time.monotonic.side_effect = lambda: now[0]
    http.time.sleep.side_effect = lambda delay: now.__setitem__(0, now[0] + delay)
    starts = []

    def record(*args, **kwargs):
        starts.append(now[0])
        return response({"results": []})

    get.side_effect = record
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lambda _: OpenAlex().search("query"), range(6)))
    assert starts == pytest.approx([100 + i / 3 for i in range(6)])
