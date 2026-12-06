"""Data integrity and bounded-reading tests; no mathematical proof claims."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from research_context import bounded_output, claim_summary, encode, parser, run
from research_index import RegistryError, ResearchIndex


class ResearchContextTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.result_a = {"id": "A", "statement": "For nonzero q, A has property P.",
                         "proof": "sections/a.tex", "status": "proof_written",
                         "limits": ["q = 0 is excluded"], "verification": [],
                         "custom_mathematical_field": {"values": [3, 1, 2]}}
        self.result_b = {"id": "B", "claim": "Under hypothesis H, use A.",
                         "proof": "sections/b.tex", "status": "conditional",
                         "dependencies": ["A"], "hypothesis": "H"}
        self.state = {
            "schema_version": 4, "project_id": "test", "research_execution": {"mode": "paused_by_user"},
            "resume_point": {"candidate_task_id": "T", "next_action": "Wait for a research restart instruction."},
            "registry": {
                "project": "research/results/project.json", "tasks": "research/results/tasks.json",
                "documents": "research/results/documents.json", "classification": "research/classification_branches.json",
                "result_count": 2,
                "modules": [{"id": "one", "title": "One", "path": "research/results/one.json", "count": 2}],
            },
        }
        self.classification = {
            "schema_version": 2, "branches": [{"id": "BRANCH", "predicate": "q != 0", "children": ["left", "right"]}],
            "known_charts": [
                {"id": "A", "global_coverage": False, "result_ref": "A",
                 "from_result": {"current_result": "statement", "current_proof": "proof"}, "special_values": [0]},
                {"id": "SPECIAL", "current_result": "A restricted to one special stratum", "result_ref": "A",
                 "from_result": {"current_proof": "proof"}, "conditions": {"a": 1}},
            ],
        }
        self.write("research/STATE.json", self.state)
        self.write("research/results/one.json", {"schema_version": 1, "module": "one", "results": [self.result_a, self.result_b]})
        self.write("research/results/project.json", {"schema_version": 1, "project": {"next_task_id": "T", "scope": "S"}})
        self.write("research/results/documents.json", {"schema_version": 1, "documents": {}})
        self.write("research/results/tasks.json", {"schema_version": 1, "tasks": [{"id": "T", "objective": "Study P"}],
                                                   "resume_candidates": {"task_id": "T", "objective": "One candidate", "background_reading": [], "parallel_background_reading": []}})
        self.write("research/classification_branches.json", self.classification)

    def write(self, path, data):
        target = self.root / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")

    def index(self):
        return ResearchIndex(self.root)

    def test_all_claim_fields_and_ordered_values_survive_loading(self):
        index = self.index()
        self.assertEqual(index.get_claim("A"), self.result_a)
        self.assertEqual(index.get_claim("B"), self.result_b)
        self.assertEqual(index.materialize_state()["mathematical_results"], [self.result_a, self.result_b])
        self.assertEqual(index.validate()["results"], 2)

    def test_alias_is_one_claim_and_resolves_dependencies(self):
        self.result_a["aliases"] = ["OLD-A"]
        self.result_b["dependencies"] = ["OLD-A"]
        self.write("research/results/one.json", {"schema_version": 1, "module": "one",
                                                  "results": [self.result_a, self.result_b]})
        index = self.index()
        self.assertEqual(index.get_claim("OLD-A"), self.result_a)
        self.assertEqual(index.module_for_claim("OLD-A"), "one")
        self.assertEqual([r["id"] for r in index.explicit_dependents("A")], ["B"])
        self.assertEqual([r["id"] for r in index.iter_results()], ["A", "B"])
        self.assertEqual(index.validate()["results"], 2)
        self.result_a["aliases"] = ["B"]
        self.write("research/results/one.json", {"schema_version": 1, "module": "one",
                                                  "results": [self.result_a, self.result_b]})
        with self.assertRaises(RegistryError):
            list(self.index().iter_results())

    def test_shared_fields_resolve_and_branch_specific_fields_survive(self):
        resolved = self.index().resolve_classification()
        self.assertEqual(resolved["known_charts"][0], {
            "id": "A", "global_coverage": False, "special_values": [0],
            "current_result": self.result_a["statement"], "current_proof": self.result_a["proof"],
        })
        self.assertEqual(resolved["known_charts"][1]["current_result"], "A restricted to one special stratum")
        self.assertEqual(resolved["known_charts"][1]["conditions"], {"a": 1})
        self.assertEqual(resolved["branches"], self.classification["branches"])

    def test_broken_shared_reference_fails(self):
        self.classification["known_charts"][0]["result_ref"] = "missing"
        self.write("research/classification_branches.json", self.classification)
        with self.assertRaises(RegistryError):
            self.index().resolve_classification()

    def test_ambiguous_inherited_and_local_field_fails(self):
        self.classification["known_charts"][0]["current_result"] = "conflicting local value"
        self.write("research/classification_branches.json", self.classification)
        with self.assertRaises(RegistryError):
            self.index().resolve_classification()

    def test_duplicate_ids_and_stale_counts_fail(self):
        data = {"schema_version": 1, "module": "one", "results": [self.result_a, self.result_a]}
        self.write("research/results/one.json", data)
        with self.assertRaises(RegistryError):
            list(self.index().iter_results())
        data["results"] = [self.result_a]
        self.write("research/results/one.json", data)
        with self.assertRaises(RegistryError):
            list(self.index().iter_results())

    def test_schema_and_external_paths_are_rejected(self):
        self.state["schema_version"] = 999
        self.write("research/STATE.json", self.state)
        with self.assertRaises(RegistryError):
            self.index()
        self.state["schema_version"] = 4
        self.state["registry"]["modules"][0]["path"] = "../outside.json"
        self.write("research/STATE.json", self.state)
        with self.assertRaises(RegistryError):
            list(self.index().iter_results())

    def test_missing_dependencies_remain_unknown(self):
        self.assertIn("unknown", claim_summary(self.result_a)["logical_dependencies"])
        self.assertEqual([r["id"] for r in self.index().explicit_dependents("A")], ["B"])
        self.assertEqual(self.index().explicit_dependents("not-recorded"), [])
        result = run(self.index(), parser().parse_args(["dependents", "not-recorded"]))
        self.assertIn("does not establish absence", result["note"])

    def test_output_budget_is_valid_json_and_omissions_are_explicit(self):
        items = [{"id": str(i), "value": "数" * 600} for i in range(4)]
        for budget in (600, 1200, 2400):
            result = bounded_output("search", items, total=4, max_chars=budget)
            output = encode(result) + "\n"
            self.assertLessEqual(len(output), budget)
            self.assertEqual(json.loads(output)["omitted"], 4 - result["returned"])
            for returned in result["items"]:
                self.assertIn(returned, items)

    def test_large_single_record_is_not_silently_cut(self):
        record = {"id": "long", "statement": "x" * 20000}
        result = bounded_output("claim", [record], total=1, max_chars=600)
        self.assertEqual(result["returned"], 0)
        self.assertEqual(result["omitted"], 1)
        self.assertLessEqual(len(encode(result)) + 1, 600)

    def test_status_never_loads_the_result_modules(self):
        index = self.index()
        with patch.object(index, "get_module", side_effect=AssertionError("unexpected whole-module load")):
            result = run(index, parser().parse_args(["status"]))
        self.assertEqual(result["items"][0]["research_execution"]["mode"], "paused_by_user")

    def test_task_default_does_not_expand_background_reading(self):
        data = {"schema_version": 1, "tasks": [{"id": "T", "objective": "Study P"}],
                "resume_candidates": {"task_id": "T", "objective": "One candidate", "background_reading": ["do-not-open.tex"] * 65,
                                      "parallel_background_reading": ["another.tex"] * 13}}
        self.write("research/results/tasks.json", data)
        result = run(self.index(), parser().parse_args(["task", "T"]))
        self.assertEqual(result["items"][0]["background_reading_count"], 65)
        self.assertNotIn("do-not-open.tex", encode(result))
        expanded = run(self.index(), parser().parse_args(["task", "T", "--expand", "--max-chars", "20000"]))
        self.assertIn("do-not-open.tex", encode(expanded))

    def test_pagination_and_preview_disclosure(self):
        record = copy.deepcopy(self.result_a)
        record["statement"] = "x" * 500
        preview = claim_summary(record, preview=True)
        self.assertTrue(preview["statement_truncated"])
        result = bounded_output("search", [{"id": "last"}], total=9, offset=8, max_chars=600)
        self.assertEqual(result["offset"], 8)
        self.assertEqual(result["omitted"], 9 - result["returned"])

    def test_work_card_is_a_proposal_and_is_found_without_expanding_background(self):
        card = {"id": "one-input", "parent_task_id": "T", "status": "proposed_not_started",
                "first_action": "Choose one input only after authorization.",
                "completion_condition": "State remaining obligations.", "fallback": "Choose a different input.",
                "seed_sources": []}
        path = self.root / "research/results/tasks.json"
        data = json.loads(path.read_text())
        data["work_cards"] = [card]
        self.write("research/results/tasks.json", data)
        self.assertEqual(self.index().get_task("one-input"), card)
        result = run(self.index(), parser().parse_args(["task", "one-input"]))
        self.assertEqual(result["items"][0]["task"]["status"], "proposed_not_started")
        self.assertEqual(result["items"][0]["research_execution"]["mode"], "paused_by_user")
        self.assertEqual(self.index().validate()["proposed_work_cards"], 1)
        card["parent_task_id"] = "unknown"
        self.write("research/results/tasks.json", data)
        with self.assertRaises(RegistryError):
            self.index().validate()


if __name__ == "__main__":
    unittest.main()
