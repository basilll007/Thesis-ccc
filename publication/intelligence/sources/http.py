"""Shared anonymous transport and response checks for literature sources."""
from __future__ import annotations

import hashlib
import html
import json
import re
import threading
import time
from contextlib import suppress
from email.utils import parsedate_to_datetime
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.parse import urlencode, urlsplit

import requests

from ..contracts import Paper, SourceUnavailable

_locks = {}
_guard = threading.Lock()
_last = {}
_TTL = 14 * 86400


def _request(url, params):
    host = urlsplit(url).hostname
    with _guard:
        lock = _locks.setdefault(host, threading.Lock())
    # Serialize per host (Crossref's public pool allows only one in flight).
    with lock:
        interval = 1.0 if host == "api.crossref.org" else 1 / 3
        delay = _last.get(host, -interval) + interval - time.monotonic()
        if delay > 0:
            time.sleep(delay)
        _last[host] = time.monotonic()
        return requests.get(url, params=params, timeout=20, allow_redirects=False,
                            headers={"User-Agent": "reference-validator/1.0"})


def _delay(value, attempt):
    fallback = 2 ** attempt
    try:
        seconds = float(value)
    except (TypeError, ValueError):
        try:
            seconds = parsedate_to_datetime(value).timestamp() - time.time()
        except (TypeError, ValueError, OverflowError, AttributeError):
            return fallback
    return min(30, max(fallback, seconds))


def _save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    stream = NamedTemporaryFile("w", dir=path.parent, delete=False)
    tmp = Path(stream.name)
    try:
        with stream:
            json.dump(data, stream)
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def get_json(url: str, params: dict, cache_dir: Path | None = None, *,
             missing_ok: bool = False) -> dict | None:
    """None denotes a 404 on a single-record lookup only."""
    if cache_dir is not None:
        key = url + "?" + urlencode(sorted(params.items()), doseq=True)
        path = cache_dir / (hashlib.sha256(key.encode()).hexdigest() + ".json")
        with suppress(OSError, ValueError):
            if time.time() - path.stat().st_mtime < _TTL:
                data = json.loads(path.read_bytes())
                if isinstance(data, dict):
                    return data

    for attempt in range(3):
        retry = None
        try:
            response = _request(url, params)
            status = response.status_code
            if status == 200:
                data = response.json()
                if not isinstance(data, dict):
                    raise ValueError
                if cache_dir is not None:
                    with suppress(OSError):
                        _save(path, data)
                return data
            if status == 404 and missing_ok:
                return None
            reason = f"HTTP {status}"
            if status < 500 and status not in (408, 429):
                break
            retry = response.headers.get("Retry-After")
        except (requests.RequestException, ValueError):
            reason = "transport or JSON error"
        if attempt < 2:
            time.sleep(_delay(retry, attempt))
    raise SourceUnavailable(f"{urlsplit(url).hostname}: {reason}") from None


def clean(value):
    value = html.unescape(value or "")
    value = re.sub(r"</?(?:[\w.-]+:)?(?:p|br|title|sec)\b[^>]*>", " ", value, flags=re.I)
    return " ".join(re.sub(r"</?[A-Za-z][^>]*>", "", value).split())


def doi(value):
    return re.sub(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", "",
                  (value or "").strip().lower())


def records(data, *keys):
    """Require the documented list envelope, including for empty searches."""
    for key in keys:
        if not isinstance(data, dict):
            raise SourceUnavailable("Malformed response")
        data = data.get(key)
    if not isinstance(data, list):
        raise SourceUnavailable("Missing result list")
    return data


def papers(rows, parse, limit) -> list[Paper]:
    result = []
    for row in rows:
        if len(result) >= limit:
            break
        if not isinstance(row, dict):
            continue
        try:
            paper = parse(row)
        except (ValueError, TypeError, AttributeError, IndexError, KeyError):
            continue
        if paper.title or paper.doi or paper.pmid or paper.source_id:
            result.append(paper)
    return result
