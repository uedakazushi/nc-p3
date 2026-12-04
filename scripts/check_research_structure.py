#!/usr/bin/env python3
"""Offline entry/registry checks; no mathematical proof or task is executed."""
from __future__ import annotations
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

from research_index import ResearchIndex
from build_research_navigation import navigation_report

ROOT = Path(__file__).resolve().parents[1]


def check(root):
    errors = []
    policy = json.loads((root / "research/context_policy.json").read_text(encoding="utf-8"))
    if policy.get("schema_version") != 1:
        raise ValueError("unsupported context policy schema")
    sizes = {}
    for name, maximum in policy["entry_max_bytes"].items():
        path = root / name
        if not path.is_file():
            errors.append("missing entry: " + name)
            continue
        sizes[name] = path.stat().st_size
        if sizes[name] > maximum:
            errors.append(f"entry grew beyond its role: {name} {sizes[name]} > {maximum} bytes; relocate detail, keep proofs")
        if re.search(r"第\d+版の", path.read_text(encoding="utf-8")):
            errors.append("chronological result paragraph in entry: " + name)
    startup = sum((root / name).stat().st_size for name in policy["startup_files"])
    if startup > policy["startup_max_bytes"]:
        errors.append(f"startup input {startup} > {policy['startup_max_bytes']} bytes")

    index = ResearchIndex(root)
    counts = index.validate()
    state = index.state
    if "mathematical_results" in state or "known_charts" in state:
        errors.append("full result registry embedded in STATE")
    for key in ("read_first", "parallel_read_first"):
        if key in state.get("resume_point", {}):
            errors.append("background bibliography restored as mandatory startup list: " + key)
    if state.get("research_execution", {}).get("mode") not in ("paused_by_user", "active"):
        errors.append("execution mode must explicitly distinguish paused/active")

    # Test actual bounded default responses. All commands are read-only queries.
    query_sizes = []
    queries = [[], ["tasks"], ["task", state["resume_point"]["candidate_task_id"]],
               ["module", "residual-geometry"]]
    task_data = index._read(index.registry["tasks"])
    cards = task_data.get("work_cards", [])
    if isinstance(cards, dict):
        cards = list(cards.values())
    for card in cards:
        queries.append(["task", card["id"]])
        for key in ("initial_sources", "seed_sources", "read_first"):
            if len(card.get(key, [])) > policy["initial_source_max_count"]:
                errors.append("work card has too much mandatory reading: " + card["id"])
    for args in queries:
        run = subprocess.run([sys.executable, str(root / "scripts/research_context.py"),
                              "--root", str(root), *args], capture_output=True, text=True)
        if run.returncode:
            errors.append("context command failed " + repr(args) + ": " + run.stderr.strip())
            continue
        if len(run.stdout) > policy["default_query_max_chars"]:
            errors.append("default context output exceeds policy: " + repr(args))
        data = json.loads(run.stdout)
        if data["returned"] != len(data["items"]) or data["omitted"] < 0:
            errors.append("incorrect context counts: " + repr(args))
        if data["total_matches"] != data["returned"] + data["omitted"]:
            errors.append("incorrect omission accounting: " + repr(args))
        query_sizes.append({"command": args or ["status"], "chars": len(run.stdout)})

    classification = index._read(index.registry["classification"])
    claims = {r["id"]: r for r in index.iter_results()}
    duplicates = []
    for chart in classification["known_charts"]:
        source = claims.get(chart.get("result_ref", chart["id"]))
        if source:
            for target, field in (("current_result", "statement"), ("current_result", "claim"), ("current_proof", "proof")):
                if target in chart and field in source and chart[target] == source[field]:
                    duplicates.append(chart["id"] + ":" + target)
    if duplicates:
        errors.append(f"{len(duplicates)} duplicate result fields; use ID references: " + ", ".join(duplicates[:5]))

    markdown = [root / p for p in ("README.md", "AGENTS.md", "START_CODEX_ja.md", "research/classification_architecture.md")]
    for folder in ("docs", "research/modules", "research/guides"):
        markdown.extend((root / folder).glob("*.md"))
    for path in markdown:
        for dest in re.findall(r"\]\(([^)]+)\)", path.read_text(encoding="utf-8")):
            dest = dest.strip().split(" ", 1)[0].split("#", 1)[0]
            if not dest or re.match(r"(?:[a-z][a-z0-9+.-]*:|//)", dest, re.I):
                continue
            target = (path.parent / dest).resolve()
            if not target.is_relative_to(root) or not target.exists():
                errors.append(f"broken local link {path.relative_to(root)}: {dest}")
    nav = navigation_report(root, list(index.iter_results()))
    errors.extend("navigation: " + str(e) for e in nav.get("errors", []))
    return {"entry_bytes": sizes, "startup_bytes": startup, "registry": counts,
            "query_output": query_sizes, "navigation": nav, "errors": errors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--json", action="store_true", help="print measured metadata")
    args = parser.parse_args()
    try:
        report = check(args.root.resolve())
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print("FAIL: " + str(exc), file=sys.stderr)
        return 1
    if args.json:
        print(json.dumps(report, ensure_ascii=False, indent=2))
    elif report["errors"]:
        for error in report["errors"]:
            print("FAIL: " + error)
    else:
        print(f"PASS: bounded entries ({report['startup_bytes']} startup bytes), result references, queries and navigation.")
        print("NOTE: structure only; mathematical proofs and dependencies are not certified.")
    return 1 if report["errors"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
