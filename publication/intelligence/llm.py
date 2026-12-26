"""OpenAI and Gemini behind the project's existing spend meter.

Every call passes ThreadSafeMeteredClient (reused from run_bio_studio): it refuses unpriced models, reserves the
worst case against the cap before sending, and logs usage. SDK retries are off so no attempt escapes the meter.
Keys are read from the environment or publication/.env by load_env() and are never logged.
"""
from __future__ import annotations

import json
import os
import re
import time
from types import SimpleNamespace as NS

import yaml
from pydantic import BaseModel, ValidationError

from . import PUB
from common import load_env
from run_manuscript import SpendCapReached, redact

EMAIL = re.compile(r"[\w.+-]+@[\w-]+\.[\w.]+")
KEYS = {"openai": "OPENAI_API_KEY", "gemini": "GEMINI_API_KEY"}


class ModelFailure(RuntimeError):
    """No usable answer after the configured attempts. Callers fall back to the deterministic result and say so."""


def provider(model: str) -> str:
    return "gemini" if model.startswith("gemini") else "openai"


def prices(cfg: dict) -> dict:
    return {**yaml.safe_load((PUB / "config/prices.yaml").read_text(encoding="utf-8")), **cfg["models"]["prices"]}


def resolve_roles(cfg: dict, available: set[str]) -> tuple[dict[str, str], list[str]]:
    """Map each role to a model whose provider has a key, and say when that costs independence."""
    m, notes = cfg["models"], []
    roles = dict(m["roles"])
    for role, model in roles.items():
        if provider(model) not in available and available:
            roles[role] = m["fallback"][sorted(available)[0]]
            notes.append(f"{role}: no {provider(model)} key, using {roles[role]}")
    if roles["critic"] == roles["framer"]:
        notes.append("critic and framer are the same model, so the framing review is not independent")
    return roles, notes


def preflight(cfg: dict, max_usd: float | None) -> tuple[list[str], list[str]]:
    load_env()
    fail = []
    have = {p for p, k in KEYS.items() if os.environ.get(k)}
    if not have:
        fail.append("no OPENAI_API_KEY or GEMINI_API_KEY in the environment or publication/.env")
    if not max_usd or max_usd <= 0:
        fail.append("--max-usd is required for a live run")
    roles, notes = resolve_roles(cfg, have)
    table = prices(cfg)
    fail += [f"no price recorded for {m}" for m in sorted(set(roles.values())) if m not in table]
    if "gemini" in {provider(m) for m in roles.values()} and "gemini" in have:
        if os.environ.get("GEMINI_PAID_TIER_CONFIRMED", "").lower() != "yes":
            fail.append("paid tier not confirmed (GEMINI_PAID_TIER_CONFIRMED)")
        if os.environ.get("VERTEX_AI_PROJECT"):
            fail.append("VERTEX_AI_PROJECT is set and could select another billing path; unset it")
    if os.environ.get("MATERIALS_DISCLOSURE_AUTHORISED", "").lower() != "yes":
        fail.append("disclosure of unpublished material not authorised (MATERIALS_DISCLOSURE_AUTHORISED)")
    return fail, notes


class Dispatch:
    """Presents both SDKs through the one method the meter calls."""

    def __init__(self):
        self.models, self._c = self, {}

    def _client(self, p):
        if p not in self._c:
            if p == "openai":
                from openai import OpenAI
                self._c[p] = OpenAI(api_key=os.environ[KEYS[p]], max_retries=0, timeout=300)
            else:
                from google import genai
                from google.genai import types
                self._c[p] = genai.Client(api_key=os.environ[KEYS[p]], http_options=types.HttpOptions(
                    timeout=300_000, retry_options=types.HttpRetryOptions(attempts=1)))
        return self._c[p]

    def generate_content(self, model, contents, config):
        cl = self._client(provider(model))
        if provider(model) == "gemini":
            from google.genai import types
            r = cl.models.generate_content(model=model, contents=contents, config=types.GenerateContentConfig(
                system_instruction=config.system_instruction, max_output_tokens=config.max_output_tokens,
                temperature=config.temperature, response_mime_type="application/json"))
            cut = any("MAX_TOKENS" in str(x.finish_reason) for x in (r.candidates or []))
            return NS(text=r.text or "", usage_metadata=r.usage_metadata, truncated=cut)
        # store=False: do not retain unpublished text. Reasoning models reject `temperature`, so it is not sent.
        r = cl.responses.create(model=model, instructions=config.system_instruction, input=contents, store=False,
                                max_output_tokens=config.max_output_tokens, text={"format": {"type": "json_object"}})
        if r.usage is None:
            # An incomplete response may report no usage. Raising lets the meter charge the worst case
            # rather than recording a call that cost real money as free.
            raise RuntimeError(f"OpenAI response {r.status} with no usage reported")
        return NS(text=r.output_text or "", truncated=r.status != "completed",
                  usage_metadata=NS(prompt_token_count=r.usage.input_tokens, candidates_token_count=r.usage.output_tokens,
                                    thoughts_token_count=0))      # OpenAI output_tokens already include reasoning


class Models:
    def __init__(self, cfg: dict, roles: dict, cap: float, usage_path, inner=None):
        from run_bio_studio import ThreadSafeMeteredClient
        m = cfg["models"]
        self.roles, self.attempts = roles, m["attempts"]
        self.meter = ThreadSafeMeteredClient(inner or Dispatch(), dict(max_output_tokens=m["max_output_tokens"],
                                             temperature=m["temperature"]), prices(cfg), cap, usage_path)

    def ask(self, role: str, stage: str, system: str, user: str, schema: type[BaseModel]) -> BaseModel:
        if redact(user) != user or EMAIL.search(user):
            raise ModelFailure("input contains a credential or an e-mail address; nothing was sent")
        system += "\n\nReturn one JSON object and nothing else, matching this JSON schema:\n" + json.dumps(schema.model_json_schema())
        extra, why = "", ""
        budget = self.meter.cfg["max_output_tokens"]
        try:
            return self._attempts(role, stage, system, user, schema, budget)
        finally:
            self.meter.cfg["max_output_tokens"] = budget      # never leave a raised budget behind

    def _attempts(self, role, stage, system, user, schema, budget):
        extra, why = "", ""
        for n in range(self.attempts):
            conf = NS(system_instruction=system, tools=None, max_output_tokens=None, temperature=None)
            try:
                r = self.meter.generate_content(self.roles[role], user + extra, conf, stage_override=stage)
            except Exception as e:                      # SpendCapReached is a BaseException and passes through
                why = type(e).__name__
                time.sleep(min(2 ** n, 8))              # a rate limit needs a pause, not an instant second try
                continue
            if getattr(r, "truncated", False):
                why = "truncated answer"
                # Repeating the same request with the same budget truncates identically, and a reasoning
                # model spends that budget on thinking again. Give it room once, and ask for less prose.
                self.meter.cfg["max_output_tokens"] = budget * 2
                extra = "\n\nYour previous answer was cut off before it ended. Answer again, as briefly as the schema allows."
                continue
            try:
                return schema.model_validate_json(re.sub(r"^```(?:json)?\s*|\s*```$", "", r.text.strip()))
            except ValidationError as e:
                why = "invalid structure"
                extra = "\n\nYour previous answer was rejected: " + "; ".join(
                    f"{'.'.join(map(str, x['loc']))}: {x['msg']}" for x in e.errors()[:5])
        raise ModelFailure(why)
