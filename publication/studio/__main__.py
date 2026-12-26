"""Run from publication/ with python -m studio."""

import argparse
import json
from pathlib import Path

from pydantic import ValidationError

from . import store, views
from .intake import Request, preflight


def main():
    parser = argparse.ArgumentParser()
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("preflight", "run"):
        commands.add_parser(name).add_argument("--request", type=Path, required=True)
    commands.add_parser("status").add_argument("--run-id", required=True)
    commands.add_parser("serve").add_argument("--port", type=int, default=8000)
    args = parser.parse_args()
    if args.command == "serve":
        import uvicorn

        uvicorn.run("studio.api:app", host="127.0.0.1", port=args.port)
        return 0
    store.init()
    try:
        if args.command == "status":
            result = views.snapshot(args.run_id)
        else:
            req = Request.model_validate_json(args.request.read_bytes()).resolve()
            result = (
                preflight(req) if args.command == "preflight" else store.submit(req)
            )
        print(json.dumps(result))
        return 0 if result.get("ready", True) else 2
    except (ValidationError, OSError, store.Conflict):
        print(json.dumps({"error": "Invalid request, unknown run or busy runner."}))
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
