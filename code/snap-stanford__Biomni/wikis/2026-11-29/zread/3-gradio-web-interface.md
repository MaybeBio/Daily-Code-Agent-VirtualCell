

The Gradio Web Interface is Biomni's built-in, zero-code way to interact with the **A1 biomedical agent** from your browser. Rather than writing Python scripts, you launch a locally hosted chat application where you can type natural-language research tasks, upload data files, and watch the agent reason, write code, execute it, and return answers in real time. This page covers how to install, launch, configure, and understand the interface — everything is implemented in a single method, `launch_gradio_demo()`, on the `A1` agent class.

![Biomni Logo](https://github.com/snap-stanford/Biomni/blob/main/figs/biomni_logo.png?raw=true)

## What You Get: A Browser Window into the A1 Agent

The interface is not a separate application — it is a method attached to the `A1` agent you already know. Once your agent is initialized, one call spins up a web server on port `7860`:

```python
from biomni.agent import A1

agent = A1(path='./data', llm='claude-sonnet-4-20250514')
agent.launch_gradio_demo()
```

The interface then becomes available at `http://localhost:7860`. Everything the agent can do on the command line — tool retrieval, code execution, R/Bash support, and final answers — happens inside this web UI, streamed live to your browser as the agent works.

Sources: [README.md](README.md#L166-L175), [a1.py](biomni/agent/a1.py#L2627-L2639)

**Where this lives in the repository:**

```
snap-stanford/Biomni/
├── README.md                  # Quick-start docs incl. Gradio section
└── biomni/
    └── agent/
        ├── __init__.py        # Exports A1
        └── a1.py              # A1 class + launch_gradio_demo() (L2627-3001)
```

Sources: [__init__.py](biomni/agent/__init__.py#L1-L2), [a1.py](biomni/agent/a1.py#L2627-L3001)

## Installation and Version Requirements

Gradio is an **optional dependency** — the core Biomni package works without it, so you must install it separately. Critically, Biomni pins Gradio to **version 5.x**, because Gradio 6.0 introduced breaking API changes that the interface does not yet support:

```bash
pip install "gradio>=5.0,<6.0"
```

| Requirement | Value | Why It Matters |
|---|---|---|
| Gradio version | `>=5.0, <6.0` | Gradio 6.x changed APIs; Biomni's UI uses `gr.ChatMessage` and `type="messages"` chatbots from the 5.x API |
| Port | `7860` (fixed default) | Gradio's default port; ensure it is free on your machine |
| API keys | `.env` or shell exports | The underlying A1 agent needs an LLM provider configured (see [Quick Start](2-quick-start)) |

> [!TIP]
> If you have Gradio 6.x already installed in your environment, the `launch_gradio_demo()` call will likely fail or render incorrectly. Downgrade explicitly with `pip install "gradio==5.*"` before launching.

Sources: [README.md](README.md#L177-L182), [a1.py](biomni/agent/a1.py#L2640-L2644)

## Launching the Interface: Parameters

The method accepts four parameters that control networking, sharing, and security:

```python
agent.launch_gradio_demo(
    thread_id=42,
    share=False,
    server_name="0.0.0.0",
    require_verification=False,
)
```

| Parameter | Default | Description |
|---|---|---|
| `thread_id` | `42` | Conversation thread identifier passed to the LangGraph memory checkpointer; use distinct values to isolate conversation state |
| `share` | `False` | When `True`, creates a temporary public Gradio share link so others can try your agent over the internet |
| `server_name` | `"0.0.0.0"` | Bind address. Use `"127.0.0.1"` to restrict access to your local machine only |
| `require_verification` | `False` | When `True`, shows an access-code gate before the chat UI loads |

Sources: [a1.py](biomni/agent/a1.py#L2627-L2639), [README.md](README.md#L184-L189)

## Interface Architecture: How a Message Flows

For beginners, the key idea is this: the web page itself is *thin*. It collects your input, hands it to the A1 agent's LangGraph workflow, and then **streams** the agent's internal events back into two chat windows as a sequence of updates. Here is the full round trip:

```mermaid
flowchart LR
    U["👤 User<br/>(browser at :7860)"] -->|"text + files"| MT["MultimodalTextbox"]
    MT -->|"submit event"| GR["generate_response()<br/>(generator function)"]
    GR -->|"HumanMessage list"| LG["LangGraph A1 Workflow<br/>(recursion_limit=500)"]
    LG -->|"retrieval"| TR["Tool/Data/Know-How<br/>Retrieval"]
    LG -->|"ReAct steps"| TG["Tag parsing:<br/>&lt;solution&gt; &lt;execute&gt; &lt;observation&gt;"]
    TG -->|"yield x2"| MC["Main Chatbot<br/>✅ Answers"]
    TG -->|"yield x2"| IC["Executor Chatbot<br/>🤔🛠️ Steps"]
    MC --> U
    IC --> U
```

The **`generate_response` function is a Python generator**: every time the agent produces a new event (a reasoning snippet, a code block, an observation), the function `yield`s the updated state of *both* chat windows, which Gradio pushes to the browser incrementally. This is why you see the agent's progress live instead of waiting for a final answer.

Sources: [a1.py](biomni/agent/a1.py#L2668-L2703), [a1.py](biomni/agent/a1.py#L2736-L2766), [a1.py](biomni/agent/a1.py#L2983-L2996)

## The Dual-Chatbot Layout

When the page loads, you see two side-by-side chat panels of equal size (800px tall), each with copy and share buttons. This split mirrors how the agent separates *presentation* from *process*:

| UI Element | What Appears There | Fed By |
|---|---|---|
| **Biomni A1 Agent** (left) | Your prompts, a brief "Executor is working on it 👉" status, and the final `<solution>` answer with a ✅ badge | `main_history` |
| **Biomni Executor** (right) | The full inner loop: 🤔 Reasoning steps, 🛠️ code blocks being executed, 📦 observations (auto-collapsed), and a 🔄 completion marker | `inner_history` |

Below the two panels sits a single `MultimodalTextbox` where you type your task and optionally attach files. Submitting clears the box automatically for your next question.

Sources: [a1.py](biomni/agent/a1.py#L2945-L2997), [a1.py](biomni/agent/a1.py#L2668-L2681)

## Real-Time Streaming: Reasoning, Code, and Observations

Under the hood, the A1 agent communicates using structured tags in its message stream. The interface intercepts each streamed message and routes its tagged segments to the appropriate panel with appropriate formatting:

| Tag | Meaning | UI Treatment |
|---|---|---|
| *(plain text before tags)* | Agent reasoning | 🤔 "Reasoning" step in Executor panel |
| `<solution>...</solution>` | Final answer | ✅ "Answer" message in Main panel (shown once) |
| `<execute>...</execute>` | Code to run | 🛠️ Syntax-highlighted code block with status ticker |
| `<observation>...</observation>` | Execution output | Collapsible observation block + timing in Executor panel |

One detail worth knowing: the interface auto-detects the execution **language** from a shebang-style prefix inside the code. A block starting with `#!R` renders as R code, and `#!BASH` or `#!CLI` renders as Bash — otherwise it is treated as Python.

Sources: [a1.py](biomni/agent/a1.py#L2746-L2839), [a1.py](biomni/agent/a1.py#L2783-L2807)

If the stream ends without an explicit solution tag, the interface falls back gracefully: it strips out any leftover execute/observation tags from the last message and displays whatever remains as a 📝 Summary — or a generic "Task completed" notice if nothing usable is left. Before tool retrieval begins, the Executor panel also shows a "Retrieving relevant tools, data lake items, and libraries..." status, and if retrieval fails, the agent continues with all tools rather than aborting.

Sources: [a1.py](biomni/agent/a1.py#L2706-L2730), [a1.py](biomni/agent/a1.py#L2899-L2939)

## File Handling: Uploads and Generated Artifacts

File I/O works in both directions. On the **input** side, the `MultimodalTextbox` accepts multiple attachments; each uploaded file's path is appended to your prompt text so the agent knows the file exists and can act on it.

On the **output** side, the interface scans every observation for generated file paths ending in supported extensions:

| File Type | UI Behavior |
|---|---|
| `.png`, `.jpg`, `.jpeg`, `.gif`, `.bmp`, `.webp` | Rendered inline as an 🖼️ Image Preview via `gr.Image` |
| `.pdf` | 📄 "Found PDF at: …" message with the absolute path |
| Anything else | Ignored by the file detector (still visible in the observation text) |

The detector searches three locations for each matched path — as given (absolute), relative to your current working directory, and relative to the agent's data path — so plots written anywhere sensible still show up in the UI.

Sources: [a1.py](biomni/agent/a1.py#L2649-L2650), [a1.py](biomni/agent/a1.py#L2683-L2686), [a1.py](biomni/agent/a1.py#L2841-L2895)

## Access Verification and Deployment Options

For shared or semi-public deployments, set `require_verification=True`. The interface then renders a password-protected gate page ("Biomni A1 Agent - Access Verification") instead of the chat UI; only after the correct code is entered does the main interface become visible. The built-in access code is `Biomni2025`.

| Deployment Goal | Recommended Settings |
|---|---|
| Private local use | `server_name="127.0.0.1"` (localhost only) |
| LAN access from other machines | Default `server_name="0.0.0.0"` |
| Quick public demo link | `share=True` (temporary Gradio-hosted tunnel) |
| Protected shared instance | `share=True, require_verification=True` |

You can also give feedback on individual responses: hovering over an assistant message in the Main panel exposes a like button, which is wired to a handler that logs the interaction (a hook point for collecting human feedback).

Sources: [a1.py](biomni/agent/a1.py#L2654-L2666), [a1.py](biomni/agent/a1.py#L2948-L2961), [a1.py](biomni/agent/a1.py#L2999-L3001), [a1.py](biomni/agent/a1.py#L2941-L2943)

## Conversation Memory Across Turns

> [!TIP]
> The interface keeps its own lightweight transcript (`main_history_copy`) of every user and final-answer message. On each new submission, this transcript is replayed into LangGraph `HumanMessage`/`AIMessage` objects — so multi-turn conversations carry context, while intermediate tool noise stays out of what the model sees.

The transcript is also filtered defensively: the placeholder "Executor is working on it 👉" status message is deliberately excluded when rebuilding the message list, so the agent never mistakes a UI nicety for an actual assistant turn. Combined with the configurable `thread_id` (default `42`) and LangGraph's in-memory checkpointer, this gives you a persistent but fully in-process conversation state — restarting the Python process resets the chat.

Sources: [a1.py](biomni/agent/a1.py#L2652-L2653), [a1.py](biomni/agent/a1.py#L2676), [a1.py](biomni/agent/a1.py#L2688-L2703)

## Quick Reference Card

| Task | How |
|---|---|
| Install UI dependency | `pip install "gradio>=5.0,<6.0"` |
| Launch | `agent.launch_gradio_demo()` |
| Open in browser | `http://localhost:7860` |
| Restrict to localhost | `server_name="127.0.0.1"` |
| Public share link | `share=True` |
| Enable access code | `require_verification=True` (code: `Biomni2025`) |
| Upload data | Attach via the MultimodalTextbox; paths are passed to the agent |
| See agent's work | Right panel ("Biomni Executor") — reasoning, code, observations |

## Where to Go Next

This page covered the browser surface of the agent. To go deeper along the documentation path:

- [Quick Start](2-quick-start) — installation, API key setup, and first `agent.go()` call if you haven't done that yet
- [Biomni 101 Notebook](4-biomni-101-notebook) — scripted, notebook-based usage as an alternative to the web UI
- [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow) — the state machine your chats are streamed from
- [Tool Execution Sandbox and Timeouts](11-tool-execution-sandbox-and-timeouts) — how the 🛠️ code blocks actually run
- [MCP External Tool Integration](17-mcp-external-tool-integration) — extending the agent with external servers, including the `expose_biomni_server` example under `tutorials/examples/`