from types import SimpleNamespace

from skills import SkillExecutionResult
from workflow import EnhancedWorkflowExecutor, EnhancedWorkflowNodes, EnhancedWorkflowRouter, WorkflowStatus
import workflow as workflow_module


def test_route_after_planning_uses_auto_code_for_gap():
    route = EnhancedWorkflowRouter.route_after_planning({"plan_has_gap": True, "task_plan": {"RNA": {"methods": {"harmony": {}}}}})

    assert route == "auto_code"


def test_route_after_planning_accepts_dict_style_plans(monkeypatch):
    monkeypatch.setattr(workflow_module.SKILL_CONFIG, "enable_agent_debate", True)

    route = EnhancedWorkflowRouter.route_after_planning(
        {
            "careful_mode": True,
            "task_plan": {"RNA": {"methods": {"harmony": {}}}},
        }
    )

    assert route == "debate"


def test_should_heal_respects_pipeline_outcomes(monkeypatch):
    monkeypatch.setattr(workflow_module.SKILL_CONFIG, "enable_auto_synthesis", True)

    assert EnhancedWorkflowRouter.should_heal({"pipeline_completed": True}) == "insights"
    assert EnhancedWorkflowRouter.should_heal({"pipeline_error": "boom"}) == "heal"


def test_plan_pipeline_falls_back_when_planner_is_unavailable(monkeypatch):
    nodes = EnhancedWorkflowNodes()
    nodes._agents_loaded = True
    nodes._planner = None
    nodes._agent_load_error = "planner unavailable"

    state = nodes.plan_pipeline({"task_intent": "RNA_INTEGRATION", "modality": "RNA", "parameters": {}})

    assert state["workflow_status"] == WorkflowStatus.PLANNING.value
    assert state["task_plan"]["RNA"]["methods"]
    assert any(signal.get("code") == "planner_fallback" for signal in state.get("degradation_signals", []))


def test_save_results_refreshes_degradation_summary(monkeypatch):
    nodes = EnhancedWorkflowNodes()

    def fake_execute(name, state):
        state["output_path"] = "out.h5ad"
        state["report_path"] = "report.md"
        return SkillExecutionResult(success=True, state=state, skill_name=name, execution_time=0.01)

    monkeypatch.setattr(nodes.skill_executor, "execute", fake_execute)
    state = {
        "adata": object(),
        "parameters": {},
        "degradation_signals": [{"severity": "warning", "code": "warn_1"}],
    }

    updated = nodes.save_results(state)

    assert updated["degradation_summary"]["total"] == 1
    assert updated["degradation_summary"]["highest_severity"] == "warning"
    assert updated["report_path"] == "report.md"


def test_executor_retries_with_simple_workflow_when_graph_returns_none(monkeypatch):
    executor = EnhancedWorkflowExecutor()

    class NullWorkflow:
        def invoke(self, state):
            return None

    class SimpleWorkflow:
        def invoke(self, state):
            state["workflow_status"] = WorkflowStatus.COMPLETED.value
            state["output_path"] = "artifact.h5ad"
            return state

    monkeypatch.setattr(executor.builder, "build_enhanced_workflow", lambda: NullWorkflow())
    monkeypatch.setattr(executor.builder, "_build_simple_workflow", lambda: SimpleWorkflow())

    result = executor.run(data_path="synthetic.h5ad", task_intent="RNA_INTEGRATION")

    assert result.workflow_status == WorkflowStatus.COMPLETED.value
    assert result.output_path == "artifact.h5ad"


def test_auto_generate_code_fails_cleanly_without_coder():
    nodes = EnhancedWorkflowNodes()
    nodes._agents_loaded = True
    nodes._coder = None

    state = nodes.auto_generate_code({"task_intent": "plot umap"})

    assert state["workflow_status"] == WorkflowStatus.FAILED.value
    assert state["error_info"]["message"] == "CoderAgent not available"


def test_auto_generate_code_one_shot_marks_pipeline_completed():
    nodes = EnhancedWorkflowNodes()
    nodes._agents_loaded = True
    nodes._coder = SimpleNamespace(process=lambda state: SimpleNamespace(success=True, state={**state, "generated_code": "result = 1"}))

    state = nodes.auto_generate_code({"task_intent": "plot umap", "is_one_shot": True})

    assert state["workflow_status"] == WorkflowStatus.COMPLETED.value
    assert state["pipeline_completed"] is True
    assert state["auto_code_type"] == "ephemeral"


def test_execute_pipeline_captures_exception_and_moves_to_healing():
    nodes = EnhancedWorkflowNodes()
    nodes._agents_loaded = True
    nodes._preprocess = SimpleNamespace(run=lambda state: (_ for _ in ()).throw(RuntimeError("boom")))
    nodes._integrate = None
    nodes._evaluate = None
    nodes._reporter = None

    state = nodes.execute_pipeline({})

    assert state["workflow_status"] == WorkflowStatus.HEALING.value
    assert state["pipeline_completed"] is False
    assert state["pipeline_error"] == "boom"


def test_heal_pipeline_updates_status_from_skill_result(monkeypatch):
    nodes = EnhancedWorkflowNodes()

    class FakeHealingSkill:
        def __init__(self, config):
            self.config = config

        def safe_execute(self, state):
            state["healing_completed"] = True
            state.setdefault("healing_trace", []).append({"status": "ok"})
            return SimpleNamespace(state=state)

    monkeypatch.setattr("skills.SelfHealingPipelineSkill", FakeHealingSkill)

    state = nodes.heal_pipeline({"pipeline_error": "boom"})

    assert state["workflow_status"] == WorkflowStatus.COMPLETED.value
    assert state["healing_completed"] is True


def test_generate_insights_short_circuits_when_disabled(monkeypatch):
    nodes = EnhancedWorkflowNodes()
    monkeypatch.setattr(workflow_module.SKILL_CONFIG, "enable_insight_generation", False)

    state = nodes.generate_insights({})

    assert state["workflow_status"] == WorkflowStatus.COMPLETED.value