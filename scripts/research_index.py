#!/usr/bin/env python3
"""Read the current research registry without loading mathematical source text.

Module membership is a navigation aid, not a mathematical partition. Explicit
``dependencies`` fields are author declarations of mixed provenance; missing
fields mean unknown, never an empty or complete logical dependency graph.
"""
from __future__ import annotations

import copy
import json
from pathlib import Path


class RegistryError(ValueError):
    """Invalid or inconsistent current registry data."""


class ResearchIndex:
    STATE_SCHEMA = 4
    RECORD_SCHEMA = 1
    CLASSIFICATION_SCHEMA = 2

    def __init__(self, root=None):
        self.root = Path(root or Path(__file__).resolve().parents[1]).resolve()
        self.state = self._read("research/STATE.json")
        self._require_schema(self.state, self.STATE_SCHEMA, "research/STATE.json")
        self.registry = self.state.get("registry", {})
        self.modules = self.registry.get("modules", [])
        if not isinstance(self.modules, list) or not self.modules:
            raise RegistryError("STATE.registry.modules must be a nonempty list")
        self._unique(self.modules, "module")
        for module in self.modules:
            if not isinstance(module.get("path"), str):
                raise RegistryError("each module needs a path")
            if not isinstance(module.get("count"), int) or module["count"] < 0:
                raise RegistryError("each module needs a nonnegative count")
        self._module_cache = {}
        self._claim_cache = None
        self._alias_cache = None

    def _path(self, relative):
        path = (self.root / relative).resolve()
        if not path.is_relative_to(self.root):
            raise RegistryError("registry path leaves repository: " + relative)
        return path

    def _read(self, relative):
        try:
            return json.loads(self._path(relative).read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            raise RegistryError(f"{relative}: {exc}") from exc

    @staticmethod
    def _require_schema(data, version, name):
        if not isinstance(data, dict) or data.get("schema_version") != version:
            raise RegistryError(f"{name}: expected schema_version {version}")

    @staticmethod
    def _unique(records, kind):
        ids = []
        for record in records:
            if not isinstance(record, dict) or not isinstance(record.get("id"), str) or not record["id"]:
                raise RegistryError(f"{kind}: every record needs a nonempty id")
            ids.append(record["id"])
        if len(ids) != len(set(ids)):
            raise RegistryError(f"duplicate {kind} id")

    def _record_file(self, key, value_key):
        relative = self.registry.get(key)
        if not isinstance(relative, str):
            raise RegistryError("missing registry path: " + key)
        data = self._read(relative)
        self._require_schema(data, self.RECORD_SCHEMA, relative)
        if value_key not in data:
            raise RegistryError(f"{relative}: missing {value_key}")
        return data

    def get_project(self):
        return self._record_file("project", "project")["project"]

    def document_paths(self):
        return self._record_file("documents", "documents")["documents"]

    def get_tasks(self):
        data = self._record_file("tasks", "tasks")
        self._unique(data["tasks"], "task")
        return data["tasks"]

    def get_work_cards(self):
        data = self._record_file("tasks", "tasks")
        cards = data.get("work_cards", [])
        if not isinstance(cards, list):
            raise RegistryError("work_cards must be a list")
        self._unique(cards, "work card")
        self._unique(data["tasks"] + cards, "task/work card")
        return cards

    def resume_candidates(self):
        return self._record_file("tasks", "resume_candidates")["resume_candidates"]

    def get_task(self, task_id):
        for task in self.get_tasks() + self.get_work_cards():
            if task["id"] == task_id:
                return task
        raise KeyError("unknown task: " + task_id)

    def get_module(self, module_id):
        if module_id not in self._module_cache:
            module = next((m for m in self.modules if m["id"] == module_id), None)
            if module is None:
                raise KeyError("unknown module: " + module_id)
            data = self._read(module["path"])
            self._require_schema(data, self.RECORD_SCHEMA, module["path"])
            if data.get("module") != module_id or not isinstance(data.get("results"), list):
                raise RegistryError("module identity or results mismatch: " + module_id)
            results = data["results"]
            if len(results) != module["count"]:
                raise RegistryError("stale module count: " + module_id)
            self._unique(results, "claim in " + module_id)
            for result in results:
                for key in ("proof", "status"):
                    if not isinstance(result.get(key), str) or not result[key]:
                        raise RegistryError(f"{result['id']}: missing {key}")
                if not any(isinstance(result.get(k), str) for k in ("statement", "claim")):
                    raise RegistryError(result["id"] + ": missing statement/claim")
                if "dependencies" in result and not isinstance(result["dependencies"], list):
                    raise RegistryError(result["id"] + ": dependencies must be a list")
            self._module_cache[module_id] = results
        return self._module_cache[module_id]

    def _claims(self):
        if self._claim_cache is None:
            records = {}
            for module in self.modules:
                for result in self.get_module(module["id"]):
                    if result["id"] in records:
                        raise RegistryError("duplicate claim id across modules: " + result["id"])
                    records[result["id"]] = result
            if len(records) != self.registry.get("result_count"):
                raise RegistryError("STATE.registry.result_count does not match modules")
            aliases = {}
            for record in records.values():
                names = record.get("aliases", [])
                if not isinstance(names, list):
                    raise RegistryError("aliases must be a list: " + record["id"])
                for alias in names:
                    if not isinstance(alias, str) or not alias or alias in records or alias in aliases:
                        raise RegistryError("invalid or duplicate claim alias: " + str(alias))
                    aliases[alias] = record["id"]
            self._alias_cache = aliases
            self._claim_cache = records
        return self._claim_cache

    def iter_results(self):
        """Yield each complete current result once, in navigation module order."""
        yield from self._claims().values()

    def get_claim(self, claim_id):
        try:
            records = self._claims()
            return records[self._alias_cache.get(claim_id, claim_id)]
        except KeyError as exc:
            raise KeyError("unknown claim: " + claim_id) from exc

    def module_for_claim(self, claim_id):
        claim_id = self.get_claim(claim_id)["id"]
        for module in self.modules:
            if any(result["id"] == claim_id for result in self.get_module(module["id"])):
                return module["id"]
        raise KeyError(claim_id)

    def resolve_classification(self):
        """Resolve shared fields; retain every branch-specific field and list order.

        ``schema_version`` describes storage. The resolved representation uses
        schema 1 because it contains complete ordinary records, with no reference
        directives. It is a view, not a second checked-in source of truth.
        """
        path = self.registry.get("classification", "research/classification_branches.json")
        data = self._read(path)
        self._require_schema(data, self.CLASSIFICATION_SCHEMA, path)
        if not isinstance(data.get("known_charts"), list):
            raise RegistryError(path + ": known_charts must be a list")
        resolved = copy.deepcopy(data)
        resolved["schema_version"] = 1
        self._unique(resolved["known_charts"], "chart")
        for chart in resolved["known_charts"]:
            reference = chart.pop("result_ref", None)
            mapping = chart.pop("from_result", None)
            if reference is None and mapping is None:
                continue
            if not isinstance(reference, str) or not isinstance(mapping, dict) or not mapping:
                raise RegistryError("incomplete chart reference: " + chart["id"])
            try:
                source = self.get_claim(reference)
            except KeyError as exc:
                raise RegistryError(str(exc)) from exc
            for target, source_key in mapping.items():
                if target in chart:
                    raise RegistryError(f"{chart['id']}: inherited field also written locally: {target}")
                if source_key not in source:
                    raise RegistryError(f"{chart['id']}: unknown source field {source_key}")
                chart[target] = copy.deepcopy(source[source_key])
        return resolved

    def explicit_dependents(self, reference):
        """Declared dependency mentions, including exact claim aliases; completeness is unknown."""
        try:
            record = self.get_claim(reference)
            names = {record["id"], *record.get("aliases", [])}
        except KeyError:
            names = {reference}
        return [r for r in self.iter_results() if any(x in names for x in r.get("dependencies", []) if isinstance(x, str))]

    def search(self, terms, module=None):
        needles = [term.casefold() for term in terms]
        results = self.get_module(module) if module else self.iter_results()
        return [r for r in results if all(term in json.dumps(r, ensure_ascii=False).casefold() for term in needles)]

    def materialize_state(self):
        """Expanded current view for structural tools; never an entrypoint to print."""
        result = copy.deepcopy(self.get_project())
        result.update(copy.deepcopy(self.state))
        result["tasks"] = copy.deepcopy(self.get_tasks())
        result["work_cards"] = copy.deepcopy(self.get_work_cards())
        result["mathematical_results"] = list(self.iter_results())
        result["document_paths"] = self.document_paths()
        result["resume_candidates"] = self.resume_candidates()
        return result

    def validate(self):
        """Validate registry shape and references, not mathematical truth."""
        results = list(self.iter_results())
        project = self.get_project()
        if not isinstance(project, dict):
            raise RegistryError("project metadata must be an object")
        documents = self.document_paths()
        if not isinstance(documents, dict):
            raise RegistryError("document catalog must be an object")
        for relative in documents.values():
            if not isinstance(relative, str) or not self._path(relative).is_file():
                raise RegistryError("missing document catalog path: " + str(relative))
        tasks = self.get_tasks()
        cards = self.get_work_cards()
        task_ids = {t["id"] for t in tasks}
        for card in cards:
            if card.get("parent_task_id") not in task_ids:
                raise RegistryError("unknown work-card parent: " + card["id"])
            for key in ("first_action", "completion_condition", "fallback"):
                if not card.get(key):
                    raise RegistryError(f"{card['id']}: missing {key}")
            for source in card.get("seed_sources", []):
                relative, label = source.get("path"), source.get("label")
                if not isinstance(relative, str) or not self._path(relative).is_file():
                    raise RegistryError("missing work-card source: " + str(relative))
                if not isinstance(label, str) or "\\label{" + label + "}" not in self._path(relative).read_text(encoding="utf-8"):
                    raise RegistryError("missing work-card source label: " + str(label))
        candidates = self.resume_candidates()
        if candidates.get("task_id") not in {t["id"] for t in tasks}:
            raise RegistryError("resume candidate task not present")
        for key in ("background_reading", "parallel_background_reading"):
            paths = candidates.get(key, [])
            if not isinstance(paths, list):
                raise RegistryError(key + " must be a list")
            for relative in paths:
                if not isinstance(relative, str) or not self._path(relative).is_file():
                    raise RegistryError("missing candidate reading path: " + str(relative))
        classification = self.resolve_classification()
        return {
            "results": len(results), "modules": len(self.modules), "tasks": len(tasks),
            "proposed_work_cards": len(cards),
            "known_charts": len(classification["known_charts"]),
            "declared_dependency_records": sum("dependencies" in r for r in results),
            "scope": "registry structure and references only; not proof verification",
        }


def load_state(root=None):
    """Compatibility entry for structural checks, returning the expanded view."""
    return ResearchIndex(root).materialize_state()
