"""Each rule of design_docs_check.py fails on the defect it names. Run: python scripts/test_design_docs_check.py"""

from __future__ import annotations

import contextlib
import io
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import design_docs_check

PVR = "### R1: First\n\ntext\n\n### R2: Second\n"
AND = "| ID | What |\n|---|---|\n| rr-1 | a key |\n"
PLAN = """## Phase 0
**P0.1 Seal**
- Closes: all (the referee target) · Blocked by: none · GPU: no
- Verify: it runs.

## Phase 1
**P1.1 One**
- Closes: R1 · Blocked by: P0.1 · GPU: no · Resource: rr-1
- Verify (unit): it works.

**P1.2 Two**
- Closes: R1, R2 (part) · Blocked by: P0.1, P1.1 ·
  GPU: no
- Verify: it works.

## Notes
"""


class DesignDocsCheck(unittest.TestCase):
    def problems(
        self, pvr: str = PVR, plan: str | None = PLAN, design: str | None = AND
    ) -> str:
        with tempfile.TemporaryDirectory() as tmp:
            for name, text in (("PVR.md", pvr), ("PLAN.md", plan), ("AND.md", design)):
                if text is not None:
                    (Path(tmp) / name).write_text(text, encoding="utf-8")
            return "\n".join(design_docs_check.check(Path(tmp))[0])

    def edited(self, old: str, new: str) -> str:
        self.assertIn(old, PLAN)
        return self.problems(plan=PLAN.replace(old, new, 1))

    def test_consistent_documents_pass(self):
        self.assertEqual(self.problems(), "")

    def test_define_stage_passes_and_says_so(self):
        self.assertEqual(self.problems(plan=None, design=None), "")
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "PVR.md").write_text(PVR, encoding="utf-8")
            self.assertIn("PLAN-ABSENT", design_docs_check.check(Path(tmp))[1])

    def test_one_of_plan_and_design_missing(self):
        self.assertIn("must come together", self.problems(design=None))
        self.assertIn("must come together", self.problems(plan=None))

    def test_nothing_to_check_is_a_failure(self):
        self.assertIn("no requirement found", self.problems(pvr="# PVR\n"))
        self.assertIn("no task found", self.problems(plan="# Plan\n"))
        with tempfile.TemporaryDirectory() as tmp:
            self.assertIn("missing", design_docs_check.check(Path(tmp))[0][0])

    def test_requirement_no_task_names(self):
        self.assertIn("no task closes R2", self.edited("R1, R2 (part)", "R1"))

    def test_requirement_named_only_in_a_parenthesis_is_not_closed(self):
        self.assertIn(
            "no task closes R2", self.edited("R1, R2 (part)", "R1 (R2 lands later)")
        )

    def test_fields_on_separate_bullets(self):
        plan = PLAN.replace(" ·\n  GPU: no", "").replace(" · GPU: no", "")
        plan = plan.replace(" · ", "\n- ")
        self.assertNotIn("·", plan)
        self.assertEqual(self.problems(plan=plan), "")
        # An id in the text after a field is neither closed nor a blocker.
        plan = plan.replace("- Closes: R1, R2 (part)", "- Closes: R1")
        plan = plan.replace("(unit): it works.", "(unit): R2 works, as P1.2 needs.")
        self.assertEqual(self.problems(plan=plan), "PLAN.md: no task closes R2")

    def test_unknown_requirement(self):
        self.assertIn("closes R9", self.edited("Closes: R1 ·", "Closes: R1, R9 ·"))

    def test_blocker_that_is_unknown_or_below(self):
        self.assertIn(
            "blocked by P7.7", self.edited("Blocked by: P0.1 ·", "Blocked by: P7.7 ·")
        )
        self.assertIn(
            "blocked by P1.2", self.edited("Blocked by: P0.1 ·", "Blocked by: P1.2 ·")
        )

    def test_task_blocked_by_itself(self):
        self.assertIn(
            "P1.1 is blocked by P1.1",
            self.edited("Blocked by: P0.1 ·", "Blocked by: P1.1 ·"),
        )

    def test_verify_needs_text_in_the_task_itself(self):
        for verify in (
            "- Verify:\n\n## Notes",
            "- See Verify: x\n\n## Notes\n- Verify: x",
        ):
            self.assertIn(
                "P1.2 has no `- Verify`",
                self.edited("- Verify: it works.\n\n## Notes", verify),
            )

    def test_task_with_a_missing_field(self):
        self.assertIn("P1.1 has no `Closes:`", self.edited("Closes: R1 ·", ""))
        self.assertIn(
            "P0.1 has no `Blocked by:`", self.edited("Blocked by: none ·", "")
        )
        self.assertIn(
            "P0.1 has no `- Verify`",
            self.edited("GPU: no\n- Verify: it", "GPU: no\n- It"),
        )
        self.assertIn(
            "closes no requirement", self.edited("Closes: R1 ·", "Closes: tbd ·")
        )
        self.assertIn(
            "neither a task nor", self.edited("Blocked by: none", "Blocked by: tbd")
        )

    def test_duplicate_ids(self):
        self.assertIn("P1.1 is defined twice", self.edited("**P1.2 ", "**P1.1 "))
        self.assertIn("R1 is defined twice", self.problems(pvr=PVR + "### R1: Again\n"))

    def test_every_documented_task_id_form_is_read(self):
        for task in ("1.2", "A1.2"):
            found = self.problems(
                plan=PLAN.replace("P1.2", task).replace("P0.1, P1.1 ·", "P7.7, B7.8 ·")
            )
            self.assertIn(f"{task} is blocked by P7.7", found)
            self.assertIn(f"{task} is blocked by B7.8", found)

    def test_malformed_task_heading(self):
        for heading in ("**P1.2: Two**", "### P1.2 Two", "**P1.2** Two"):
            self.assertIn(
                "P1.2 is not a task heading", self.edited("**P1.2 Two**", heading)
            )

    def test_exit_code_and_output(self):
        def run(*args: str) -> tuple[int, str]:
            out = io.StringIO()
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
                return design_docs_check.main(
                    ["design_docs_check.py", *args]
                ), out.getvalue()

        with tempfile.TemporaryDirectory() as tmp, contextlib.chdir(tmp):
            root = Path("airdlc/context/demo")
            root.mkdir(parents=True)
            for name, text in (("PVR.md", PVR), ("PLAN.md", PLAN), ("AND.md", AND)):
                (root / name).write_text(text, encoding="utf-8")
            code, out = run("demo")
            self.assertEqual(code, 0, out)
            self.assertIn("2 requirements closed by 3 plan tasks", out)
            (root / "PLAN.md").write_text(
                PLAN.replace("rr-1", "rr-8"), encoding="utf-8"
            )
            code, out = run("demo")
            self.assertEqual(code, 1)
            self.assertIn("rr-8 is not a row", out)
            self.assertEqual(run("absent")[0], 1)
            for args in ((), ("demo", "demo"), ("../demo",)):
                self.assertEqual(run(*args)[0], 2, args)

    def test_unknown_resource(self):
        plan = PLAN.replace("rr-1", "rr-8")
        self.assertIn("rr-8 is not a row", self.problems(plan=plan))
        # A mention in the prose is not a row.
        prose = AND + "\nrr-8 is discussed here.\n"
        self.assertIn("rr-8 is not a row", self.problems(plan=plan, design=prose))

    def test_dangling_link(self):
        self.assertIn("dangling link", self.problems(plan=PLAN + "[x](gone.md)\n"))


if __name__ == "__main__":
    unittest.main()
