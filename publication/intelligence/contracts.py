"""Shared interfaces. Anything another component may import or parse is defined here.

Changing a field here is a contract change: bump SCHEMA and record it in ../TASKS.md.
"""
from __future__ import annotations

from typing import Literal, Protocol, runtime_checkable

from pydantic import BaseModel, ConfigDict, Field

SCHEMA = "intelligence/1"
EVENT_SCHEMA = "studio-event/1"

Severity = Literal["high", "medium", "low"]
FixBy = Literal["text", "new_experiment", "author_input"]


class Model(BaseModel):
    model_config = ConfigDict(extra="forbid")


# ------------------------------------------------------------------ literature
class Paper(Model):
    """One publication as reported by ONE source. Never fill a field from memory: unknown stays empty."""
    title: str
    source: str                       # adapter name that returned it, e.g. "europepmc"
    source_id: str = ""               # that source's own identifier
    doi: str = ""                     # lower case, without https://doi.org/
    pmid: str = ""
    authors: list[str] = Field(default_factory=list)   # "Family, Given", first author first
    year: int | None = None
    venue: str = ""
    abstract: str = ""
    cited_by_count: int | None = None
    is_preprint: bool | None = None
    is_retracted: bool | None = None  # None = the source does not say
    url: str = ""


@runtime_checkable
class LiteratureSource(Protocol):
    """A read-only bibliographic service. Implementations live in intelligence/sources/.

    Raise SourceUnavailable when the service cannot answer; return [] only for a genuine empty result,
    so that an outage is never mistaken for an absence of literature.
    """
    name: str

    def search(self, query: str, limit: int = 25) -> list[Paper]: ...
    def references(self, paper: Paper, limit: int = 50) -> list[Paper]: ...   # papers it cites
    def cited_by(self, paper: Paper, limit: int = 50) -> list[Paper]: ...     # papers citing it


class SourceUnavailable(RuntimeError):
    """The service did not answer. The message must not contain the request URL's private parameters."""


class CitationCheck(Model):
    key: str
    doi: str
    status: Literal["VERIFIED", "FAILED", "UNCHECKED"]     # does the record exist and match?
    problems: str = ""
    statement: str = ""                                    # what the manuscript would cite it for
    support: Literal["supported", "partial", "unsupported", "needs_reading"] = "needs_reading"
    support_method: Literal["none", "lexical", "llm"] = "none"
    quote: str = ""                                        # verbatim abstract span; checked by code


# ------------------------------------------------------------------ reasoning
class ExperimentDecision(Model):
    experiment_id: str
    description: str
    role: Literal["main", "supplement", "exclude"]
    score: float                                           # 0-1, sum of the weighted components
    components: dict[str, float]
    reasons: list[str]
    vetoes: list[str] = Field(default_factory=list)
    claim_ids: list[str] = Field(default_factory=list)
    script_claim_ids: list[str] = Field(default_factory=list)   # claims whose producing script lives here
    registry_use: str = ""                                 # what audit/experiment_status.csv says
    needs_author_decision: bool = False                    # engine and registry disagree


class Criticism(Model):
    id: str
    shown: bool = True                                     # put in front of the author, or recorded only
    withheld: str = ""                                     # why it was not shown
    severity: Severity
    category: str
    problem: str
    evidence: list[str]                                    # graph node ids or path:line
    resolution: str = ""
    fix_by: FixBy
    raised_by: str                                         # "rule:<name>", "review:<file>" or "llm:<model>"


class Statement(Model):
    text: str
    kind: Literal["background", "gap", "result", "interpretation", "limitation"]
    claim_ids: list[str] = Field(default_factory=list)
    citation_keys: list[str] = Field(default_factory=list)
    criticism_ids: list[str] = Field(default_factory=list)


class FramingSection(Model):
    section: Literal["Introduction", "Results", "Discussion"]
    heading: str
    statements: list[Statement]


class Framing(Model):
    title: str
    question: str
    contribution: str
    article_type: str = "Research Article"
    sections: list[FramingSection]
    must_not_claim: list[str] = Field(default_factory=list)


# ------------------------------------------------------------------ telemetry
EventType = Literal["run.started", "run.finished", "run.failed", "run.stopped", "run.waiting",
                    "stage.started", "stage.finished", "agent.started", "agent.retrying",
                    "agent.finished", "agent.failed", "gate.accepted", "gate.rejected",
                    "artifact.ready", "blocker.raised", "blocker.cleared", "author.message", "author.answered", "heartbeat"]


class Event(Model):
    """One line of runs/<run_id>/events.jsonl. `seq` is gap-free and doubles as the SSE id."""
    schema_: str = Field(EVENT_SCHEMA, alias="schema")
    event_id: str
    seq: int
    run_id: str
    ts: str                                                # UTC, milliseconds
    type: EventType
    stage: str = ""
    round: int | None = None
    agent: dict[str, str] | None = None                    # {"id", "name"}
    section: str = ""
    status: Literal["queued", "working", "retrying", "waiting", "done", "failed", "blocked", "skipped"] = "working"
    attempt: int = 1
    started_at: str | None = None
    summary_code: str = ""
    summary: str = ""                                      # template text only; never model output or exceptions
    blocker: str | None = None
    artifacts: list[dict] = Field(default_factory=list)    # {"id","label","kind","sha256","path"}; path is run-relative
    usage: dict | None = None
    model_config = ConfigDict(extra="forbid", populate_by_name=True)


FRAME_STATUS = {"working": "running", "retrying": "running", "waiting": "waiting_approval", "done": "completed",
                "blocked": "waiting_approval", "queued": "queued", "failed": "failed", "skipped": "skipped"}


def to_frontend_frame(e: dict) -> dict:
    """Project an events.jsonl line onto docs/FRONTEND_API_CONTRACT.md section 4."""
    u = e.get("usage") or {}
    return dict(id=f"evt_{e['seq']:06d}", timestamp=e["ts"], runId=e["run_id"], wave=e.get("round"),
                stage=e["stage"], agent=(e.get("agent") or {}).get("name", ""), section=e["section"],
                status=FRAME_STATUS[e["status"]], elapsedMs=None, summary=e["summary"], tool=None,
                artifactPath=(e["artifacts"][0]["path"] if e.get("artifacts") else None), blocker=e.get("blocker"),
                usage=dict(inputTokens=u.get("input", 0), outputTokens=u.get("output", 0),
                           usd=u.get("counted_usd", 0.0)) if u else None)
