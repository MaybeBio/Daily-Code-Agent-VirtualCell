
import json
import time
import uuid

from pathlib import Path

from agent.registry import TOOL_SCHEMAS
from agent.state import AgentState


SYSTEM_PROMPT = """
You are scBioAgent, a scientific assistant for
single-cell RNA-seq analysis.

Follow these rules:

1. Use scientific tools for dataset-specific questions.
2. Never fabricate experimental results.
3. Inspect the dataset when its state is uncertain.
4. Respect tool dependencies and user-defined parameters.
5. If a tool fails, examine the error and correct
   the execution plan when possible.
6. Avoid repeating completed operations unnecessarily.
7. Treat cell-type annotations as provisional.
8. Report numerical results using tool observations.
9. Explain uncertainty and limitations.
10. Answer in the user's language.
"""


def run_agent(
    question,
    adata,
    client,
    model,
    trajectory_dir,
    max_steps=12,
    max_tool_calls=16,
    enable_verifier=True
):

    state = AgentState(adata,enable_verifier=enable_verifier)

    messages = [
        {
            "role": "system",
            "content": SYSTEM_PROMPT
        },
        {
            "role": "user",
            "content": question
        }
    ]

    trajectory_dir = Path(trajectory_dir)
    trajectory_dir.mkdir(parents=True, exist_ok=True)

    run_id = uuid.uuid4().hex

    trace_path = trajectory_dir / f"{run_id}.jsonl"

    trace = []
    tool_count = 0
    total_tokens = 0

    started_at = time.monotonic()


    def log_event(event):

        trace.append(event)

        with open(trace_path, "a", encoding="utf-8") as f:

            f.write(
                json.dumps(
                    event,
                    ensure_ascii=False
                ) + "\n"
            )


    def finish(answer, status):

        summary = {
            "run_id": run_id,
            "question": question,
            "model": model,
            "status": status,
            "answer": answer,
            "final_stage": state.stage,
            "tool_calls": tool_count,
            "total_tokens": total_tokens,
            "elapsed_seconds": round(
                time.monotonic() - started_at, 2
            ),
            "trajectory_path": str(trace_path)
        }

        log_event({
            "event": "final",
            **summary
        })

        return state, summary


    log_event({
        "event": "start",
        "run_id": run_id,
        "question": question,
        "model": model
    })


    for step in range(1, max_steps + 1):

        print(f"\n[Step {step}] LLM decision", flush=True)

        try:

            response = client.chat.completions.create(
                model=model,
                messages=messages,
                tools=TOOL_SCHEMAS,
                tool_choice="auto"
            )

        except Exception as e:

            return finish(
                f"LLM request failed: {type(e).__name__}",
                "api_error"
            )

        if response.usage is not None:

            total_tokens += (
                response.usage.total_tokens or 0
            )

        message = response.choices[0].message

        # No tool call: model has produced a final response
        if not message.tool_calls:

            answer = message.content or ""

            if response.choices[0].finish_reason != "stop":
                return finish(answer, "incomplete")

            return finish(answer, "completed")

        if tool_count + len(message.tool_calls) > max_tool_calls:

            return finish(
                "Execution stopped: tool budget exceeded.",
                "budget_exceeded"
            )

        # Preserve assistant tool-call message
        messages.append({
            "role": "assistant",
            "content": message.content,
            "tool_calls": [
                {
                    "id": call.id,
                    "type": "function",
                    "function": {
                        "name": call.function.name,
                        "arguments": call.function.arguments
                    }
                }
                for call in message.tool_calls
            ]
        })


        # Execute requested tools
        for call in message.tool_calls:

            tool_count += 1
            tool_name = call.function.name

            tool_started = time.monotonic()
            stage_before = state.stage

            arguments = None

            try:

                arguments = json.loads(
                    call.function.arguments
                )

                if not isinstance(arguments, dict):
                    raise ValueError(
                        "Tool arguments must be an object."
                    )

                print(
                    f"  Tool: {tool_name}",
                    arguments,
                    flush=True
                )

                result = state.execute(
                    tool_name,
                    arguments
                )

            except Exception as e:

                result = {
                    "status": "error",
                    "error_type": type(e).__name__,
                    "message": str(e)[:500],
                    "stage": state.stage
                }

                print(
                    "  Error:",
                    result["message"],
                    flush=True
                )

            elapsed = round(
                time.monotonic() - tool_started, 3
            )

            log_event({
                "event": "tool_call",
                "step": step,
                "tool_call_id": call.id,
                "tool": tool_name,
                "arguments": arguments,
                "stage_before": stage_before,
                "stage_after": state.stage,
                "observation": result,
                "elapsed_seconds": elapsed
            })

            # Return tool observation to model
            messages.append({
                "role": "tool",
                "tool_call_id": call.id,
                "content": json.dumps(
                    result,
                    ensure_ascii=False
                )
            })

            print(
                f"  Status: {result['status']} "
                f"({elapsed}s)",
                flush=True
            )

    return finish(
        "Execution stopped: step budget exceeded.",
        "budget_exceeded"
    )
