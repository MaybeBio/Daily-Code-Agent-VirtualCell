import re
import json

from agent.registry import TOOL_REGISTRY


def parse_answer(text):

    if not isinstance(text, str):
        return None

    text = text.strip()

    # 移除开头完整的 think 内容
    text = re.sub(
        r"^(?:<think>.*?</think>\s*)+",
        "",
        text,
        flags=re.DOTALL | re.IGNORECASE
    ).strip()

    # 移除 Markdown JSON 代码块
    match = re.fullmatch(
        r"```(?:json)?\s*(.*?)\s*```",
        text,
        flags=re.DOTALL | re.IGNORECASE
    )

    if match:
        text = match.group(1).strip()

    # 解析最终答案
    try:
        obj = json.loads(text)

        if isinstance(obj, dict):
            return obj.get("answer")

    except (ValueError, TypeError):
        pass

    return None
























def exact_match(actual, expected):

    if actual is None:
        return False

    return json.dumps(
        actual, sort_keys=True
    ) == json.dumps(
        expected, sort_keys=True
    )


def normalize_arguments(tool, arguments):

    return TOOL_REGISTRY[tool]["args"].model_validate(
        arguments
    ).model_dump()


def extract_observed_answer(task_id, observation):

    if task_id == "SC001":

        return {
            "n_cells": observation["n_cells"],
            "n_genes": observation["n_genes"]
        }

    if task_id in ("SC002", "SC003"):

        return {
            "cells_after": observation["cells_after"],
            "genes_after": observation["genes_after"]
        }

    if task_id == "SC004":

        return {
            "pca_shape": observation["pca_shape"]
        }

    if task_id == "SC005":

        return {
            "n_clusters": observation["n_clusters"]
        }

    if task_id == "SC006":

        return {
            "largest_cluster_size": max(
                observation["cluster_sizes"].values()
            )
        }

    if task_id == "SC007":

        return {
            "genes": sorted([
                x["names"]
                for x in observation["markers"][:5]
            ])
        }

    if task_id == "SC008":

        candidates = [
            x for x in observation["annotations"]
            if x["candidate_type"] == "B cell"
        ]

        if len(candidates) != 1:
            return None

        return {
            "cluster_id": candidates[0]["cluster_id"],
            "n_cells": candidates[0]["n_cells"]
        }

    return None


def evaluate_run(task, result):

    answer = parse_answer(result["answer"])

    answer_correct = (
        result["status"] == "completed"
        and exact_match(answer, task["expected"])
    )

    execution_valid = False
    grounded = False

    with open(
        result["trajectory_path"],
        encoding="utf-8"
    ) as f:

        events = [
            json.loads(line)
            for line in f
        ]

    calls = [
        e for e in events
        if e["event"] == "tool_call"
    ]

    successful_calls = [
        e for e in calls
        if e["observation"]["status"] == "success"
    ]

    matched_indices = []
    matched_events = []

    for required in task["required_calls"]:

        # Check most recent successful execution of each tool
        matches = [
            (i, event)
            for i, event in enumerate(successful_calls)
            if event["tool"] == required["tool"]
        ]

        if not matches:
            break

        i, event = matches[-1]

        actual_args = normalize_arguments(
            event["tool"],
            event["arguments"]
        )

        expected_args = normalize_arguments(
            required["tool"],
            required["arguments"]
        )

        if not exact_match(actual_args, expected_args):
            break

        matched_indices.append(i)
        matched_events.append(event)

    execution_valid = (
        len(matched_events) ==
        len(task["required_calls"])
        and matched_indices == sorted(
            set(matched_indices)
        )
        and result["final_stage"] ==
        task["final_stage"]
    )

    if execution_valid:

        observation = matched_events[-1]["observation"]

        observed_answer = extract_observed_answer(
            task["task_id"],
            observation
        )

        grounded = exact_match(
            answer,
            observed_answer
        )

    # A simple, transparent evaluation reward
    reward = (
        0.7 * float(answer_correct)
        + 0.3 * float(execution_valid and grounded)
    )

    errors = [
        e for e in calls
        if e["observation"]["status"] == "error"
    ]

    warnings = [

        warning

        for e in successful_calls

        for warning in e["observation"].get(
            "verification", {}
        ).get("warnings", [])
    ]

    return {
        "answer_correct": answer_correct,
        "execution_valid": execution_valid,
        "grounded": grounded,
        "task_success": (
            answer_correct
            and execution_valid
            and grounded
        ),
        "reward": round(reward, 4),
        "tool_errors": len(errors),
        "scientific_warnings": len(warnings),
        "warnings": warnings,
        "parsed_answer": answer
    }
