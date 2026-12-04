#!/usr/bin/env python3
"""Small navigation API over current sources; never a proof-dependency oracle.

The tracked manifest contains routing rules and a few entry references, not a
copy of the result registry. Full path/label catalogs are built in memory.
The user-facing query entry is scripts/research_context.py.
"""
from __future__ import annotations

import argparse
import collections
import json
import re
from pathlib import Path
from typing import Any, Iterable

DEFAULT_ROOT = Path(__file__).resolve().parents[1]
PATH_RE = re.compile(r"(?:sections|papers|research|computations|scripts)/[^\s,;:\]\)]+")
LABEL_RE = re.compile(r"\\label\{([^}]+)\}")
ENV_RE = re.compile(r"\\begin\{(theorem|proposition|lemma|corollary|definition|remark|example|conjecture)\}")


def repository_path(root: Path, path: Path | str) -> Path:
    """Resolve a source inside root, rejecting outward symlinks and traversal."""
    root = Path(root).resolve()
    candidate = Path(path)
    if not candidate.is_absolute():
        candidate = root / candidate
    resolved = candidate.resolve()
    if not resolved.is_relative_to(root):
        raise ValueError("Navigation source resolves outside repository: " + str(path))
    return resolved


def strip_tex_comment(line: str) -> str:
    """Ignore unescaped percent comments for location parsing only.

    An even number of preceding backslashes leaves percent unescaped. The
    returned source excerpts always use the untouched original lines.
    """
    for i, char in enumerate(line):
        if char != "%":
            continue
        backslashes, j = 0, i - 1
        while j >= 0 and line[j] == "\\":
            backslashes += 1
            j -= 1
        if backslashes % 2 == 0:
            return line[:i]
    return line


def load_manifest(root: Path = DEFAULT_ROOT) -> dict[str, Any]:
    return json.loads((Path(root) / "research/modules/manifest.json").read_text(encoding="utf-8"))


def classify_path(path: str, root: Path = DEFAULT_ROOT, manifest: dict | None = None) -> str:
    """Deterministic browsing bucket. Unknown material remains unassigned.

    Longest filename prefix wins; substring rules only apply if no prefix
    matches. This convention deliberately makes no mathematical assertion.
    """
    manifest = manifest if manifest is not None else load_manifest(root)
    stem = Path(path.split(":", 1)[0]).stem
    stem = re.sub(r"^(?:verify_|check_)", "", stem)
    candidates = [
        (len(prefix), -i, module["id"])
        for i, module in enumerate(manifest["modules"])
        for prefix in module.get("prefixes", [])
        if stem.startswith(prefix)
    ]
    if candidates:
        return max(candidates)[2]
    for module in manifest["modules"]:
        if any(part in stem for part in module.get("contains", [])):
            return module["id"]
    return manifest["fallback"]


def source_paths(root: Path = DEFAULT_ROOT, manifest: dict | None = None) -> list[str]:
    """Current proof, note, code and certificate assets; no build/cache/history."""
    root = Path(root).resolve()
    manifest = manifest if manifest is not None else load_manifest(root)
    paths: set[str] = set()
    suffixes = {".tex", ".py", ".sh", ".json", ".sage", ".m", ".md", ".bib", ".csv", ".txt"}
    for directory in manifest["source_roots"]:
        base = root / directory
        repository_path(root, base)
        if not base.exists():
            continue
        for path in base.rglob("*"):
            if not path.is_file() or path.suffix not in suffixes:
                continue
            if any(part.startswith(".") or part in {"__pycache__", "build"} for part in path.relative_to(root).parts):
                continue
            repository_path(root, path)
            paths.add(path.relative_to(root).as_posix())
    # These current root-level notes/certificates predate the directory layout.
    for path in (root / "research").glob("*"):
        if path.is_file() and path.suffix in {".tex", ".json", ".bib"}:
            if path.name not in {"STATE.json", "classification_branches.json", "validation.json"}:
                repository_path(root, path)
                paths.add(path.relative_to(root).as_posix())
    return sorted(paths)


def build_label_index(root: Path = DEFAULT_ROOT) -> dict[str, list[dict[str, Any]]]:
    root = Path(root)
    result: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for path in source_paths(root):
        if not path.endswith(".tex"):
            continue
        for number, line in enumerate((root / path).read_text(encoding="utf-8").splitlines(), 1):
            # A commented-out label is not a source location.
            code = strip_tex_comment(line)
            for label in LABEL_RE.findall(code):
                result[label].append({"path": path, "line": number})
    return dict(result)


def reference_paths(reference: str) -> list[str]:
    return [m.rstrip(".\"'") for m in PATH_RE.findall(reference)]


def classify_result(
    record: dict[str, Any], root: Path = DEFAULT_ROOT,
    label_index: dict[str, list[dict[str, Any]]] | None = None,
    manifest: dict | None = None,
) -> str:
    """Route a legacy result without rewriting its proof/status fields."""
    manifest = manifest if manifest is not None else load_manifest(root)
    proof = str(record.get("proof", ""))
    paths = reference_paths(proof)
    if label_index is not None:
        # Older records address the assembled manuscript rather than a section.
        labels = [proof.split(".tex:", 1)[1]] if ".tex:" in proof else []
        if isinstance(record.get("label"), str):
            labels.append(record["label"])
        if isinstance(record.get("labels"), list):
            labels.extend(x for x in record["labels"] if isinstance(x, str))
        for label in labels:
            for location in label_index.get(label.strip(), []):
                if location["path"].startswith("sections/"):
                    paths.insert(0, location["path"])
    for path in paths:
        module = classify_path(path, root, manifest)
        if module != manifest["fallback"]:
            return module
    return manifest["fallback"]


def source_catalog(root: Path = DEFAULT_ROOT) -> list[dict[str, Any]]:
    root = Path(root)
    manifest = load_manifest(root)
    rows = []
    for path in source_paths(root, manifest):
        kind = "proof" if path.startswith(("sections/", "papers/")) else "asset"
        if path.startswith("research/notes") or path.startswith("research/guides"):
            kind = "note"
        elif path.endswith((".py", ".sh", ".sage", ".m")):
            kind = "code"
        elif path.endswith(".json"):
            kind = "data"
        rows.append({"path": path, "module": classify_path(path, root, manifest),
                     "kind": kind, "bytes": (root / path).stat().st_size})
    return rows


def source_statement(
    label: str, root: Path = DEFAULT_ROOT, *, path: str | None = None,
    max_lines: int = 80, label_index: dict | None = None,
) -> dict[str, Any]:
    """Return exact TeX around a label, never an inferred theorem statement.

    When enclosed by a theorem-like environment, return that environment up to
    its end (before the proof). Other labels yield a bounded source excerpt.
    Ambiguous labels require an explicit path; truncation is always reported.
    """
    root = Path(root)
    if max_lines < 1:
        raise ValueError("max_lines must be positive")
    labels = label_index if label_index is not None else build_label_index(root)
    locations = labels.get(label, [])
    if path is not None:
        locations = [loc for loc in locations if loc["path"] == path]
    if len(locations) != 1:
        return {"label": label, "locations": locations, "error": "label_not_found" if not locations else "ambiguous_label"}
    location = locations[0]
    lines = repository_path(root, location["path"]).read_text(encoding="utf-8").splitlines()
    code_lines = [strip_tex_comment(line) for line in lines]
    label_line = location["line"] - 1
    start, end, form = label_line, min(len(lines), label_line + max_lines), "source_excerpt"
    # Find the closest enclosing theorem-like environment. Do not mistake a
    # label in a proof for the preceding theorem's statement.
    for i in range(label_line, -1, -1):
        match = ENV_RE.search(code_lines[i])
        if not match:
            continue
        environment = match.group(1)
        terminator = "\\end{" + environment + "}"
        closing = next((j for j in range(i, len(lines)) if terminator in code_lines[j]), None)
        if closing is not None and closing >= label_line:
            start, end, form = i, closing + 1, "theorem_environment"
        break
    shown_end = min(end, start + max_lines)
    return {"label": label, "path": location["path"], "label_line": label_line + 1,
            "start_line": start + 1, "end_line": shown_end, "form": form,
            "truncated": shown_end < end,
            "text": "\n".join(lines[start:shown_end]),
            "verification": "Exact source extraction only; proof not audited by this command."}


def navigation_report(root: Path = DEFAULT_ROOT, results: Iterable[dict] | None = None) -> dict[str, Any]:
    root = Path(root)
    manifest = load_manifest(root)
    catalog = source_catalog(root)
    labels = build_label_index(root)
    errors = []
    for module in manifest["modules"]:
        if not (root / module["entry"]).is_file():
            errors.append("Missing module entry: " + module["entry"])
        for source in module.get("sources", []):
            if not (root / source["path"]).is_file():
                errors.append("Missing entry source: " + source["path"])
            elif not any(x["path"] == source["path"] for x in labels.get(source["label"], [])):
                errors.append("Missing entry label: " + source["path"] + ":" + source["label"])
    counts = collections.Counter(row["module"] for row in catalog)
    report: dict[str, Any] = {
        "scope": "navigation coverage only; no proof, branch-coverage or dependency certification",
        "source_files": len(catalog), "source_bytes": sum(x["bytes"] for x in catalog),
        "source_modules": dict(sorted(counts.items())),
        "source_kinds": dict(sorted(collections.Counter(x["kind"] for x in catalog).items())),
        "tex_labels": len(labels),
        "unassigned_query": "python scripts/research_context.py sources --module unassigned",
        "errors": errors,
    }
    if results is not None:
        records = list(results)
        result_counts = collections.Counter(classify_result(x, root, labels, manifest) for x in records)
        ids = [x.get("id") for x in records]
        if len(ids) != len(set(ids)):
            errors.append("Duplicate result IDs")
        report["result_count"] = len(records)
        report["result_modules"] = dict(sorted(result_counts.items()))
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("--check", action="store_true", help="Validate navigation entries; print bounded counts only.")
    args = parser.parse_args()
    report = navigation_report(args.root)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    if args.check and report["errors"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
