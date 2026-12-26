"""Anonymous literature services."""
from pathlib import Path

from ..contracts import LiteratureSource
from .crossref import Crossref
from .europepmc import EuropePMC
from .openalex import OpenAlex

__all__ = ["EuropePMC", "OpenAlex", "Crossref", "default_sources"]


def default_sources(cache_dir: Path | None = None) -> list[LiteratureSource]:
    return [EuropePMC(cache_dir), OpenAlex(cache_dir), Crossref(cache_dir)]
