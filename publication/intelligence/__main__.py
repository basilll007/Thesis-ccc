"""python -m intelligence run|resume|status|trace|impact|search|memory   (from publication/)"""
import argparse
import json
import sys

from . import engine, knowledge
from .memory import Memory


def main() -> int:
    ap = argparse.ArgumentParser(prog="intelligence", description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="analyse the repository, search the literature and propose a framing")
    r.add_argument("--run-id")
    r.add_argument("--backend", choices=["offline", "live"], default="offline", help="offline is free and uses no model")
    r.add_argument("--literature", choices=["online", "cached", "off"], default="online")
    r.add_argument("--max-usd", type=float, help="spending limit, required for --backend live")
    r.add_argument("--name", default="", help="a short name for this run, used in its id")
    r.add_argument("--goal", default="", help="one sentence: what this run is for")
    r.add_argument("--phase", default="explore", choices=["explore", "experiment", "draft"])
    r.add_argument("--continues", help="the run this one builds on; its result is carried forward for your approval")
    k = sub.add_parser("carry", help="approve what a new run inherits, and start it; authors only")
    k.add_argument("--run-id", required=True)
    k.add_argument("--by", required=True)
    k.add_argument("--drop", action="append", default=[], help="an item id not to inherit; repeatable")
    k.add_argument("--note", default="")
    g = sub.add_parser("satisfied", help="record that a part of the work is settled; authors only")
    g.add_argument("--with", dest="topic", required=True, choices=["experiments", "literature", "framing"])
    g.add_argument("--by", required=True)
    g.add_argument("--note", default="")
    sub.add_parser("history", help="every run: its goal, how it ended, what it left behind")
    u = sub.add_parser("resume", help="continue a run, or record the author's decision")
    u.add_argument("--run-id", required=True)
    d = u.add_mutually_exclusive_group()
    d.add_argument("--accept", action="store_const", const="accept", dest="decision", help="authors only")
    d.add_argument("--revise", action="store_const", const="revise", dest="decision", help="authors only")
    u.add_argument("--by", default="")
    u.add_argument("--note", default="")
    u.add_argument("--max-usd", type=float)
    sub.add_parser("status").add_argument("--run-id", required=True)
    y = sub.add_parser("say", help="say something to a paused run, or ask it a question (free, starts nothing)")
    y.add_argument("--run-id", required=True)
    y.add_argument("--by", required=True)
    y.add_argument("--about", default="", choices=["", "framing", "experiments", "criticisms", "references"])
    y.add_argument("text", nargs="+")
    sub.add_parser("dialogue", help="the whole conversation with a run").add_argument("--run-id", required=True)
    z = sub.add_parser("dismiss", help="a criticism you have considered and will not act on; authors only")
    z.add_argument("id", help="for example M9 or R-no-claim")
    z.add_argument("--by", required=True)
    z.add_argument("--why", required=True)
    sub.add_parser("trace", help="what a claim, figure or experiment rests on").add_argument("id", help="for example C08, E04 or claim:C08")
    sub.add_parser("impact", help="claims that may change if a file changes").add_argument("path")
    s = sub.add_parser("search", help="search research memory")
    s.add_argument("query", nargs="+")
    s.add_argument("--kind", action="append")
    sub.add_parser("memory", help="what memory holds")
    a = ap.parse_args()

    if a.cmd == "carry":
        out = engine.carry(a.run_id, a.by, a.drop, a.note)
        print(json.dumps(out, indent=1, ensure_ascii=False))
        return out["exit_code"]
    if a.cmd == "satisfied":
        print(json.dumps(engine.satisfied(a.topic, a.by, a.note), indent=1))
        return 0
    if a.cmd == "history":
        h = engine.history()
        for r in h["runs"]:
            o = r["outcome"] or {}
            print(f"{r['id']}  [{r['phase']}] {r['status']}" + (f"  <- {r['continues']}" if r["continues"] else ""))
            print(f"    goal: {r['goal'] or '(none recorded)'}")
            if o.get("what"):
                print(f"    outcome: {o['what']}")
            for l in r["lessons"]:
                print(f"    learned ({l['kind']}): {l['what']} -> {l['do_next']}")
        print("\nsettled: " + (", ".join(f"{k} by {v['by']}" for k, v in h["satisfied"].items()) or "nothing yet"))
        return 0
    if a.cmd == "say":
        out = engine.say(a.run_id, a.by, " ".join(a.text), a.about)
        print(out["message"]["text"])
        if out["answer"]:
            print("\n" + out["answer"]["text"])
        return 0
    if a.cmd == "dialogue":
        for m in engine.conversation(a.run_id)["messages"]:
            print(f"[{m['seq']}] {m['role']}{' (' + m['by'] + ')' if m['by'] else ''}: {m['text']}")
        return 0
    if a.cmd == "dismiss":
        print(json.dumps(engine.dismiss(a.id, a.by, a.why), indent=1))
        return 0
    if a.cmd in ("run", "resume", "status"):
        if a.cmd == "run":
            out = engine.run(a.run_id, a.backend, a.literature, a.max_usd,
                             name=a.name, goal=a.goal, phase=a.phase, continues=a.continues)
        elif a.cmd == "resume":
            out = engine.resume(a.run_id, a.decision, a.by, a.note, a.max_usd)
        else:
            out = engine.status(a.run_id)
        print(json.dumps(out, indent=1, ensure_ascii=False))
        return 0 if a.cmd == "status" else out["exit_code"]
    mem = Memory(engine.STATE / "research.db")
    if a.cmd == "memory":
        print(json.dumps(dict(mem.stats(), decisions_log=mem.decisions()), indent=1))
    elif a.cmd == "search":
        for h in mem.search(" ".join(a.query), a.kind):
            print(f"{h['id']}\n    {' '.join(h['snip'].split())}")
    else:
        nodes, edges = mem.graph()
        if a.cmd == "trace":
            pre = {"C": "claim:", "E": "experiment:", "F": "figure:"}
            start = a.id if ":" in a.id else pre.get(a.id[:1], "") + a.id
            if start not in {n["id"] for n in nodes}:
                sys.exit(f"{start} is not in the graph; run the engine first or check the id")
            for x in knowledge.trace(nodes, edges, start):
                print("  " * x["depth"] + f"{x['rel']} {x['dst']} [{x['basis']}] {x['text'][:110]}")
        else:
            hits = knowledge.impact(nodes, edges, a.path)
            for x in hits:
                print(f"{x['id']} [{x['basis']}] via {' -> '.join(x['via'][1:-1]) or 'direct'}")
            print(f"{len(hits)} claims or figures" + ("" if hits else " (none linked, or the file is unknown)"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
