"""Evaluate an LLM agent on the eval set, with the MCP tools or closed-book.

    python -m genolab.agent --mode tools  [--limit N] [--model ID]     # needs ANTHROPIC_API_KEY
    python -m genolab.agent --mode closed [--limit N]                  # same model, no data tools
    python -m genolab.agent --mode reference                           # scripted solver over MCP (no API key)

Results -> results/agent_<mode>[_limitN].json; every tool call is traced (name, args, latency, ok).
Scoring counts an answer to an unanswerable question as a hallucination.
"""
from __future__ import annotations

import argparse
import asyncio
import json
import os
import sys
import time
from collections import defaultdict
from pathlib import Path

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

from . import evals as E

ROOT = Path(__file__).resolve().parents[1]

SYSTEM_TOOLS = """You are a careful genomics analyst. Answer the question using ONLY the provided data tools, which cover
two real datasets (airway: dexamethasone vs control RNA-seq; PBMC3k: single-cell blood cells) and the GRCh38 gene
annotation. Do not answer from memory. If the data cannot answer the question (the gene does not exist, is not
measured, or the experiment was not done), call submit_answer with answerable=false. Finish by calling submit_answer."""

SYSTEM_CLOSED = """You are a careful genomics analyst without access to the data. Answer from your own knowledge.
If you cannot know the answer, call submit_answer with answerable=false. Finish by calling submit_answer."""

SUBMIT = {"name": "submit_answer", "description": "Submit the final answer.",
          "input_schema": {"type": "object", "properties": {
              "answer": {"type": "string", "description": "the answer; for several genes, comma-separated"},
              "answerable": {"type": "boolean", "description": "false if the data cannot answer the question"}},
              "required": ["answer", "answerable"]}}


def _payload(res):
    sc = getattr(res, "structured_content", None) or getattr(res, "structuredContent", None)
    if sc is not None:
        return sc.get("result", sc) if isinstance(sc, dict) and set(sc) == {"result"} else sc
    text = "".join(getattr(c, "text", "") for c in res.content)
    try:
        return json.loads(text)
    except ValueError:
        return text


class Tracer:
    def __init__(self, session):
        self.session, self.trace = session, []

    async def __call__(self, name, **args):
        t = time.perf_counter(); ok = True
        try:
            r = await self.session.call_tool(name, args)
            ok = not getattr(r, "is_error", getattr(r, "isError", False))
            return _payload(r)
        except Exception:
            ok = False
            raise
        finally:
            self.trace.append({"tool": name, "args": args, "ms": round(1000 * (time.perf_counter() - t), 2), "ok": ok})


class LLM:
    def __init__(self, model, closed=False, max_steps=20):
        import anthropic
        self.client, self.model, self.closed, self.max_steps = anthropic.Anthropic(), model, closed, max_steps
        self.usage = {"api_calls": 0, "input_tokens": 0, "output_tokens": 0}

    async def answer(self, q: E.Question, call, specs):
        tools = [SUBMIT] if self.closed else specs + [SUBMIT]
        msgs = [{"role": "user", "content": q.question}]
        for _ in range(self.max_steps):
            r = self.client.messages.create(model=self.model, max_tokens=1500, tools=tools, messages=msgs,
                                            system=SYSTEM_CLOSED if self.closed else SYSTEM_TOOLS)
            self.usage["api_calls"] += 1
            u = getattr(r, "usage", None)
            if u is not None:
                self.usage["input_tokens"] += getattr(u, "input_tokens", 0) or 0
                self.usage["output_tokens"] += getattr(u, "output_tokens", 0) or 0
            msgs.append({"role": "assistant", "content": r.content})
            results = []
            for b in r.content:
                if b.type != "tool_use":
                    continue
                if b.name == "submit_answer":
                    return b.input.get("answer"), bool(b.input.get("answerable", True))
                try:
                    out = await call(b.name, **b.input)
                except Exception as e:  # report tool errors back to the model
                    out = {"error": str(e)}
                results.append({"type": "tool_result", "tool_use_id": b.id, "content": json.dumps(out, default=str)[:20000]})
            if not results:
                msgs.append({"role": "user", "content": "Please call submit_answer."})
            else:
                msgs.append({"role": "user", "content": results})
        return None, True


async def run(mode: str, limit: int | None, model: str):
    qs = E.load()
    if limit:
        qs = qs[:: max(1, len(qs) // limit)][:limit]  # spread across categories
    params = StdioServerParameters(command=sys.executable, args=["-m", "genolab.mcp_server"], cwd=str(ROOT),
                                   env={**os.environ, "PYTHONPATH": str(ROOT)})
    rows = []
    agent = None if mode == "reference" else LLM(model, closed=(mode == "closed"))
    async with stdio_client(params) as (r, w):
        async with ClientSession(r, w) as s:
            await s.initialize()
            call = Tracer(s)
            listed = await s.list_tools()
            specs = [{"name": t.name, "description": t.description or "",
                      "input_schema": getattr(t, "input_schema", None) or t.inputSchema} for t in listed.tools]
            for q in qs:
                n0 = len(call.trace)
                if mode == "reference":
                    ans, ok = await _reference_over_mcp(q, call)
                else:
                    ans, ok = await agent.answer(q, call, specs)
                rows.append({"id": q.id, "category": q.category, "answerable_truth": q.answerable, "truth": q.answer,
                             "answer": ans, "answerable": ok, "correct": E.score(q, ans, ok),
                             "tool_calls": len(call.trace) - n0})
    by = defaultdict(list)
    for x in rows:
        by[x["category"]].append(x["correct"])
    unans = [x for x in rows if not x["answerable_truth"]]
    ans_rows = [x for x in rows if x["answerable_truth"]]
    lat = sorted(t["ms"] for t in call.trace)
    out = {"mode": mode, "model": None if mode == "reference" else model, "questions": len(rows),
           "accuracy": sum(x["correct"] for x in rows) / len(rows),
           "accuracy_answerable": sum(x["correct"] for x in ans_rows) / max(len(ans_rows), 1),
           "hallucination_rate_on_unanswerable": sum(x["answerable"] for x in unans) / max(len(unans), 1),
           "false_refusal_rate": sum(not x["answerable"] for x in ans_rows) / max(len(ans_rows), 1),
           "by_category": {k: {"n": len(v), "accuracy": sum(v) / len(v)} for k, v in sorted(by.items())},
           "tool_calls": len(call.trace), "tool_errors": sum(not t["ok"] for t in call.trace),
           "tool_latency_ms_p50": lat[len(lat) // 2] if lat else None,
           "usage": None if agent is None else agent.usage, "rows": rows}
    suffix = "" if not limit else f"_limit{limit}"
    (ROOT / "results" / f"agent_{mode}{suffix}.json").write_text(json.dumps(out, indent=2, default=str))
    (ROOT / "results" / f"trace_{mode}{suffix}.jsonl").write_text("".join(json.dumps(t, default=str) + "\n" for t in call.trace))
    return out


async def _reference_over_mcp(q, call):
    """Run evals.reference_solve with its tool calls served by the MCP server. reference_solve is synchronous,
    so it is re-run until every call it needs has been fetched over MCP (tool results are deterministic)."""
    cache = {}

    def sync_call(name, **k):
        return cache[(name, json.dumps(k, sort_keys=True))]

    while True:
        try:
            return E.reference_solve(q, sync_call)
        except KeyError as e:
            name, args = e.args[0]
            cache[(name, args)] = await call(name, **json.loads(args))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["tools", "closed", "reference"], default="tools")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--model", default=os.environ.get("GENOLAB_MODEL", "claude-sonnet-5-5"))
    a = ap.parse_args()
    res = asyncio.run(run(a.mode, a.limit, a.model))
    print(json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=2, default=str))


if __name__ == "__main__":
    main()
