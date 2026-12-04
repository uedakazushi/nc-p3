#!/usr/bin/env python3
"""Bounded, read-only queries over current research metadata and selected sources."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from research_index import ResearchIndex, RegistryError


def encode(value):
    return json.dumps(value, ensure_ascii=False, indent=2)


def bounded_output(command, items, *, total, offset=0, max_chars=6000, view="summary", note=None):
    """Keep valid JSON and report every item omitted by pagination or budget."""
    result = {
        "command": command, "view": view, "total_matches": total,
        "offset": offset, "returned": len(items), "omitted": total - len(items),
        "max_chars": max_chars, "items": list(items),
        "next": "Use --offset/--limit to page; --expand for full metadata; increase --max-chars explicitly if needed.",
    }
    if note:
        result["note"] = note
    while len(encode(result)) + 1 > max_chars and result["items"]:
        result["items"].pop()
        result["returned"] = len(result["items"])
        result["omitted"] = total - result["returned"]
    if result["returned"] < len(items):
        result["budget_omitted"] = len(items) - result["returned"]
        # The extra diagnostic can itself push the last remaining record over.
        while len(encode(result)) + 1 > max_chars and result["items"]:
            result["items"].pop()
            result["returned"] = len(result["items"])
            result["omitted"] = total - result["returned"]
            result["budget_omitted"] = len(items) - result["returned"]
    if len(encode(result)) + 1 > max_chars:
        result = {"command": command, "total_matches": total, "returned": 0,
                  "omitted": total, "items": [], "max_chars": max_chars,
                  "notice": "Output budget too small; increase --max-chars. No record was silently truncated."}
    return result


def claim_summary(record, *, preview=False):
    statement = record.get("statement", record.get("claim", ""))
    shortened = preview and len(statement) > 220
    result = {
        "id": record["id"], "status": record["status"],
        "statement": statement[:220] + " …" if shortened else statement,
        "statement_truncated": bool(shortened), "proof": record["proof"],
        "logical_dependencies": "declared list; completeness not certified" if "dependencies" in record else "unknown: not recorded",
    }
    if not preview and "limits" in record:
        result["limits"] = record["limits"]
    return result


def options(parser, *, suppress=False):
    default = argparse.SUPPRESS if suppress else None
    parser.add_argument("--expand", action="store_true", default=default if suppress else False,
                        help="show full selected metadata; source text only for the label command")
    parser.add_argument("--max-chars", type=int, default=default if suppress else 6000,
                        help="maximum output characters, including explicit omission notices (default 6000)")
    parser.add_argument("--limit", type=int, default=default if suppress else 12)
    parser.add_argument("--offset", type=int, default=default if suppress else 0)


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, help="repository root (normally detected automatically)")
    options(p)
    commands = p.add_subparsers(dest="command")
    for name in ("status", "tasks", "branches"):
        options(commands.add_parser(name), suppress=True)
    for name in ("task", "claim", "module", "dependents", "branch", "chart"):
        sub = commands.add_parser(name)
        sub.add_argument("id")
        options(sub, suppress=True)
    sub = commands.add_parser("search")
    sub.add_argument("terms", nargs="+")
    sub.add_argument("--module", dest="module_filter")
    options(sub, suppress=True)
    for name in ("sources", "commands"):
        sub = commands.add_parser(name)
        sub.add_argument("pattern", nargs="?", default="")
        if name == "sources":
            sub.add_argument("--module", dest="module_filter")
        options(sub, suppress=True)
    sub = commands.add_parser("label")
    sub.add_argument("id")
    sub.add_argument("--path")
    sub.add_argument("--max-lines", type=int, default=40)
    options(sub, suppress=True)
    return p


def run(index, args):
    command = args.command or "status"
    view = "expanded metadata" if args.expand else "summary"
    note = "This command does not run mathematics, verification scripts, or research tasks."
    if command == "status":
        items = [{
            "project": index.state["project_id"],
            "research_execution": index.state["research_execution"],
            "results": index.registry["result_count"],
            "modules": [{k: m[k] for k in ("id", "title", "count")} for m in index.modules],
            "candidate_task_id": index.state["resume_point"].get("candidate_task_id"),
            "next_action": index.state["resume_point"]["next_action"],
            "task_details": index.registry["tasks"],
            "proof_status_note": "Registry statuses are preserved descriptions; this query verifies no mathematical claim.",
        }]
    elif command == "tasks":
        cards = index.get_work_cards()
        items = [dict(task, proposed_work_cards=[c["id"] for c in cards if c["parent_task_id"] == task["id"]])
                 for task in index.get_tasks()]
        note += " Task status describes mathematical progress; execution is governed by research_execution, currently " + index.state["research_execution"]["mode"] + "."
    elif command == "task":
        task = index.get_task(args.id)
        candidates = index.resume_candidates()
        item = {"task": task, "research_execution": index.state["research_execution"]}
        proposed = [c["id"] for c in index.get_work_cards() if c["parent_task_id"] == args.id]
        if proposed:
            item["proposed_work_cards"] = proposed
        if candidates.get("task_id") == args.id:
            if args.expand:
                item["resume_candidates"] = candidates
            else:
                item["candidate_scope"] = candidates.get("objective")
                item["background_reading_count"] = len(candidates.get("background_reading", []))
                item["parallel_background_reading_count"] = len(candidates.get("parallel_background_reading", []))
                item["reading_rule"] = "Candidate references are not mandatory startup reading. Select one concrete proof obligation after research is authorized to resume."
        items = [item]
    elif command == "claim":
        record = index.get_claim(args.id)
        item = dict(record) if args.expand else claim_summary(record)
        item["navigation_module"] = index.module_for_claim(args.id)
        items = [item]
        note += " For a precise source statement, use label <TeX-label> --expand; metadata summaries do not replace source hypotheses."
    elif command in ("branches", "branch", "chart"):
        classification = index.resolve_classification()
        key = "known_charts" if command == "chart" else "branches"
        records = classification[key]
        if command != "branches":
            records = [r for r in records if r["id"] == args.id]
            if not records:
                raise KeyError("unknown " + command + ": " + args.id)
        if args.expand or command != "branches":
            items = records
        else:
            items = [{k: r[k] for k in ("id", "parent", "predicate", "children", "coverage") if k in r} for r in records]
        note += " Classification coverage and shared result fields are resolved from their current sources; this does not certify coverage claims."
    elif command in ("search", "module", "dependents"):
        if command == "search":
            records = index.search(args.terms, module=args.module_filter)
        elif command == "module":
            records = index.get_module(args.id)
            note += " Navigation grouping is neither a classification branch nor a dependency assertion."
        else:
            records = index.explicit_dependents(args.id)
            note += " Exact matches in declared dependencies only. No matches does not establish absence of dependents. TeX references are a separate navigation relation."
        items = [dict(r) if args.expand else claim_summary(r, preview=True) for r in records]
    elif command == "commands":
        path = index.root / "research/guides/commands.json"
        data = json.loads(path.read_text(encoding="utf-8"))
        records = data if isinstance(data, list) else data["commands"]
        items = [r for r in records if args.pattern.casefold() in json.dumps(r, ensure_ascii=False).casefold()]
        note += " Commands are examples to inspect, not an instruction to execute the entire list."
    elif command == "sources":
        from build_research_navigation import source_catalog
        records = source_catalog(index.root)
        items = [r for r in records if args.pattern.casefold() in r["path"].casefold()
                 and (not args.module_filter or r["module"] == args.module_filter)]
        note += " This is a path catalog; source bodies and certificates are not expanded."
    elif command == "label":
        from build_research_navigation import build_label_index, source_statement
        labels = build_label_index(index.root)
        locations = labels.get(args.id, [])
        if args.path:
            locations = [loc for loc in locations if loc["path"] == args.path]
        if args.expand:
            items = [source_statement(args.id, index.root, path=args.path,
                                      max_lines=args.max_lines, label_index=labels)]
            view = "bounded exact source extraction"
        else:
            items = [{"label": args.id, "locations": locations,
                      "status": "found" if locations else "not_found",
                      "next": "Use --expand for a bounded exact source statement; --path resolves ambiguous labels."}]
        note += " Extracted references are not proof dependencies or a proof audit."
    else:
        raise ValueError("unknown command")
    total = len(items)
    selected = items[args.offset:args.offset + args.limit]
    return bounded_output(command, selected, total=total, offset=args.offset,
                          max_chars=args.max_chars, view=view, note=note)


def main(argv=None):
    p = parser()
    args = p.parse_args(argv)
    if args.max_chars < 600:
        p.error("--max-chars must be at least 600")
    if args.limit < 1 or args.offset < 0:
        p.error("--limit must be positive and --offset nonnegative")
    if getattr(args, "max_lines", 1) < 1:
        p.error("--max-lines must be positive")
    try:
        result = run(ResearchIndex(args.root), args)
    except (RegistryError, KeyError, ValueError, OSError) as exc:
        print(json.dumps({"error": str(exc)}, ensure_ascii=False), file=sys.stderr)
        return 2
    print(encode(result))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
