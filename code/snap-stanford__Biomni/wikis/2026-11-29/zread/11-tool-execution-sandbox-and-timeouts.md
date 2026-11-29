

The Biomni agent does not call tools through a rigid function-calling API. Instead, the LLM emits code blocks inside `<execute>` tags, and the framework executes them in a shared, persistent environment. This page explains how that execution surface is structured: the tag protocol that routes code to Python, R, or Bash executors, the persistent Python REPL that gives the agent working memory across reasoning steps, and the two distinct timeout enforcement strategies used by the A1 and ReAct agents. Understanding these mechanics is essential for debugging hung executions, choosing timeout values, and reasoning about what state survives between agent steps.

Sources: [a1.py](biomni/agent/a1.py#L1098-L1143), [react.py](biomni/agent/react.py#L83-L152), [utils.py](biomni/utils.py#L183-L242)

## Execution Architecture Overview

The sandbox sits at the center of the agent loop. The LLM produces reasoning interleaved with tagged code blocks; a parser extracts those blocks, routes them by language marker, and dispatches them to one of three executors. The executor's stdout (or error text) is wrapped back into an `<observation>` and appended to the conversation, closing the loop. Timeouts are enforced at the dispatch layer so that a runaway script degrades into an error message the LLM can read and react to — rather than crashing the process.

```mermaid
flowchart TD
    LLM[LLM Reasoning Step] -->|emits| TAG["&lt;execute&gt; code &lt;/execute&gt;"]
    TAG --> ROUTER{Language Router<br/>shebang detection}
    ROUTER -->|default / Python| PY[run_python_repl<br/>persistent in-process namespace]
    ROUTER -->|"#!R"| R[run_r_code<br/>subprocess Rscript]
    ROUTER -->|"#!BASH / #!CLI"| BASH[run_bash_script<br/>subprocess temp file]
    PY --> TO1["run_with_timeout<br/>threading + async exception"]
    R --> TO2[subprocess.run<br/>blocking call]
    BASH --> TO2
    TO1 --> OBS["&lt;observation&gt; stdout / error / timeout message"]
    TO2 --> OBS
    OBS -->|appended to history| LLM
```

Three design constraints shape this architecture. First, the Python executor runs **in-process** so that variables defined in step *N* remain visible in step *N+1* — the agent's scratchpad is real Python memory. Second, timeout enforcement is separated from execution itself, so the mechanism can differ per agent: A1 uses threads, ReAct uses processes. Third, all timeout and failure outcomes are returned as **strings fed back into the prompt**, never raised — a failed execution is information for the next reasoning step, not a crash.

Sources: [a1.py](biomni/agent/a1.py#L21-L44), [utils.py](biomni/utils.py#L25-L180), [support_tools.py](biomni/tool/support_tools.py#L6-L44)

## The `<execute>` Protocol and Language Routing

The system prompt instructs the model to emit code inside `<execute>` tags and to declare non-Python languages with a shebang-style marker: `#!R` for R and `#!BASH` (or `#!CLI`) for shell scripts. The prompt explicitly requires that every turn contains either `<execute>` or `<solution>` — never both — and that tool call results are saved to variables and printed, since "otherwise the system will not be able to know what has been done" ([a1.py](biomni/agent/a1.py#L1124-L1142)).

The streaming execution path performs the routing with regular expressions. After matching `<execute>(.*?)</execute>`, the code is inspected for leading markers, which are stripped before dispatch:

```python
language = "python"
if code.strip().startswith("#!R"):
    language = "r"
    code = re.sub(r"^#!R", "", code, count=1).strip()
elif code.strip().startswith("#!BASH") or code.strip().startswith("#!CLI"):
    language = "bash"
    code = re.sub(r"^#!BASH|^#!CLI", "", code, count=1).strip()
```

This protocol is a deliberate architectural choice: it lets a single conversational surface mix Python data wrangling, R statistical libraries (via `ggplot2`, `limma`, etc.), and command-line bioinformatics tools (via shell scripts) without the framework needing per-language function schemas. The companion page [ReAct Reasoning Loop](10-react-reasoning-loop) covers the conversational dynamics; here the focus is what happens *after* the tag is parsed.

> [!TIP]
> Because routing is prefix-based, any leading whitespace or a comment line before `#!R` will silently route R code into the Python executor, where `library(ggplot2)` fails as a Python `SyntaxError`. The agent usually self-corrects on the next observation, but inspecting the rendered "Code:" block in the UI history is the fastest way to diagnose this.

Sources: [a1.py](biomni/agent/a1.py#L1124-L1143), [a1.py](biomni/agent/a1.py#L2783-L2807)

## The Persistent Python REPL Sandbox

The Python executor is `run_python_repl` in `biomni/tool/support_tools.py`. Despite the name "sandbox," it is an **in-process persistent namespace**, not an OS-level isolation boundary. A module-level dictionary `_persistent_namespace` is shared by every invocation, and each command is executed with `exec(command, _persistent_namespace)`. This is what gives the agent working memory: a DataFrame loaded in step 2 is still bound to its variable name when step 7 runs.

```python
_persistent_namespace = {}

def run_python_repl(command: str) -> str:
    old_stdout = sys.stdout
    sys.stdout = mystdout = StringIO()
    try:
        _apply_matplotlib_patches()
        exec(command, _persistent_namespace)
        output = mystdout.getvalue()
    except Exception as e:
        output = f"Error: {str(e)}"
    finally:
        sys.stdout = old_stdout
    return output
```

Three behaviors follow from this design. **Stdout capture** redirects `sys.stdout` to a `StringIO` for the duration of the exec, so only intentional `print()` output becomes the observation — traceback text is caught by the `except` clause and returned as an `Error: ...` string instead. **Exception swallowing** means no Python exception can propagate into the agent loop; every failure is converted to text the LLM can reason about. **Matplotlib monkey-patching** (`_apply_matplotlib_patches`) wraps `plt.show` and `plt.savefig` so figures are serialized to base64 and collected in `_captured_plots`, enabling the UI to render generated images inline.

Custom tools registered through `A1.add_tool` participate in this namespace via a different channel: they are injected into the `builtins` module under `_biomni_custom_functions`, making them resolvable from any executed code block without an import statement.

Sources: [support_tools.py](biomni/tool/support_tools.py#L6-L44), [support_tools.py](biomni/tool/support_tools.py#L81-L126), [a1.py](biomni/agent/a1.py#L330-L335)

## Timeout Enforcement: Two Strategies

The two agents enforce timeouts at different layers with different operating-system primitives, and the difference is not accidental — it directly reflects each agent's state model.

The **A1 agent** delegates to `run_with_timeout` in `biomni/utils.py`. Its docstring states the rationale explicitly: *"using threading instead of multiprocessing... allows variables to persist in the global namespace between function calls."* Since A1's REPL namespace must survive across LangGraph steps, the executor cannot run in a child process (where state would be destroyed on exit). The function spawns a **daemon thread**, waits with `thread.join(timeout)`, and if the thread is still alive, attempts a best-effort interruption by injecting a `SystemExit` exception through the CPython C API (`PyThreadState_SetAsyncExc`). The code comments acknowledge this is "a bit dangerous and not 100% reliable" — and it genuinely cannot interrupt threads stuck in C-level calls (e.g., a blocking `time.sleep` in C or an unresponsive network read). The daemon flag guarantees cleanup at interpreter exit, but between timeout and exit the zombie thread may continue consuming CPU.

The **ReAct agent** takes the opposite trade-off. Its tools are stateless LangChain tools wrapped by `_add_timeout_to_tools`, which runs each invocation in a fresh `multiprocessing.Process`. Because no shared state must survive, the wrapper can **force-kill** a stuck process with a deterministic escalation ladder: `proc.terminate()` (SIGTERM), a one-second grace period via `proc.join(1)`, and finally `os.kill(proc.pid, signal.SIGKILL)` if the process ignores termination.

```mermaid
sequenceDiagram
    participant Agent as Agent (Main Process)
    participant Exec as Executor (Thread or Process)
    Agent->>Exec: start execution
    Agent->>Agent: join(timeout_seconds)
    alt completes in time
        Exec-->>Agent: ("success", result)
    else timeout expires
        Agent->>Exec: interrupt signal
        Note over Exec,Agent: Thread: SetAsyncExc(SystemExit)<br/>best-effort, may fail on C calls<br/>Process: terminate → SIGKILL<br/>deterministic kill
        Agent-->>Agent: returns timeout error string
    end
    Agent->>Agent: error string becomes <observation> for next LLM step
```

The comparison below summarizes the trade-offs:

| Dimension | A1: `run_with_timeout` (threading) | ReAct: `_add_timeout_to_tools` (multiprocessing) |
|---|---|---|
| Isolation primitive | `threading.Thread` (daemon) | `multiprocessing.Process` |
| Namespace persistence | ✅ Shared in-process state across steps | ❌ None — each call is a fresh process |
| Kill reliability | ⚠️ Best-effort `SetAsyncExc`; ineffective against C-level blocking | ✅ SIGTERM → 1s grace → SIGKILL escalation |
| State after timeout | Zombie thread may linger until interpreter exit | Process fully destroyed |
| Memory overhead | Minimal | Full interpreter fork per invocation |
| Result transport | `queue.Queue` tuple `("success"/"error", result)` | `multiprocessing.Queue` same tuple protocol |
| Timeout message returned | "ERROR: Code execution timed out after N seconds. Please try with simpler inputs or break your task into smaller steps." | Same phrasing, prefixed with tool name |

Both paths converge on the same recovery contract: the timeout is returned as a plain string — never raised — so the LLM receives it as an observation and is explicitly prompted to decompose the task. This turns the timeout into a self-correction signal rather than a hard failure, which is central to the agent loop described in [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow).

> [!TIP]
> For long-running jobs (large `scanpy` pipelines, genome-wide enrichment), the A1 threading model means a timed-out cell keeps running in the background — repeated retries can stack zombie threads competing for CPU. Prefer raising `timeout_seconds` for workloads you know are heavy rather than relying on the timeout as a cancellation mechanism.

Sources: [utils.py](biomni/utils.py#L183-L242), [react.py](biomni/agent/react.py#L8-L10), [react.py](biomni/agent/react.py#L90-L152), [a1.py](biomni/agent/a1.py#L41)

## Subprocess Executors: R and Bash

R and Bash executions leave the process boundary entirely and run through `subprocess`, using the OS-level process as their isolation boundary. `run_r_code` writes the code to a named temp file (`.R` suffix) and invokes `Rscript`, returning `stderr` prefixed with `Error running R code:` when the return code is non-zero. `run_bash_script` goes further: it writes a temp `.sh` file, prepends a `#!/bin/bash` shebang if absent, injects `set -e` to abort on first failure (unless the script already sets it), chmods the file to `0o755`, and executes it with the **current environment variables and working directory** copied in (`env = os.environ.copy()`, `cwd = os.getcwd()`).

This inheritance is intentional: the agent's shell scripts can read `API_KEY`-style environment variables and reference files the agent created earlier via the Python REPL (which runs with the same working directory). A third helper, `run_cli_command`, provides the legacy simple path — `shlex.split` plus a direct `subprocess.run` for one-liners.

Note that these subprocess paths are **not wrapped by `run_with_timeout`** in A1's dispatch — their lifetime is bounded by the OS process, but a hung `Rscript` or Bash invocation blocks the calling thread just as an in-process timeout would. The multiprocessing-based hard-kill guarantee described above applies specifically to ReAct's tool wrappers.

Sources: [utils.py](biomni/utils.py#L25-L53), [utils.py](biomni/utils.py#L56-L144), [utils.py](biomni/utils.py#L148-L180)

## Configuring Timeouts

The timeout value flows through three layers with fallback at each: constructor argument → environment variable → dataclass default.

```mermaid
flowchart LR
    A["A1(timeout_seconds=1800)<br/>explicit constructor arg"] --> D
    B["BIOMNI_TIMEOUT_SECONDS=1800<br/>env var override"] --> C[BiomniConfig.__post_init__]
    C --> D["default_config.timeout_seconds<br/>= 600 (10 minutes)"]
    D --> E["A1.__init__ / react.__init__<br/>None → default_config fallback"]
    E --> F["self.timeout_seconds<br/>enforced at every execution"]
```

The configuration surface is intentionally small:

| Option | Default | Where | Notes |
|---|---|---|---|
| `timeout_seconds` | `600` (10 min) | `BiomniConfig` dataclass field | Applies to both code execution (A1) and each tool call (ReAct) |
| `BIOMNI_TIMEOUT_SECONDS` | — | Environment variable | Parsed with `int()`; overrides the dataclass default at init |
| Constructor `timeout_seconds=None` | falls back to `default_config` | `A1.__init__`, `react.__init__` | Sentinel pattern: `None` means "use global config" |
| Per-execution override | `timeout=600` parameter | `run_with_timeout(func, ..., timeout=600)` | Only if you call the utility directly |

A practical nuance for intermediate developers: because A1's timeout is enforced per *execute step* rather than per task, a ten-step task with heavy computation can legitimately consume 10× the configured timeout in total wall-clock time. The value tunes the upper bound of a single reasoning-execute cycle, not the whole run. When a single step times out, the returned error string nudges the model toward "simpler inputs or break your task into smaller steps" — so in practice, increasing the timeout reduces retry loops, while leaving it low encourages task decomposition at the cost of more LLM turns.

Sources: [config.py](biomni/config.py#L31-L33), [config.py](biomni/config.py#L55-L76), [a1.py](biomni/agent/a1.py#L63-L92), [a1.py](biomni/agent/a1.py#L221-L222), [react.py](biomni/agent/react.py#L44-L54), [utils.py](biomni/utils.py#L183-L187)

## Failure Semantics and the Self-Correction Loop

Every execution path in this sandbox follows one invariant: **executors return strings, never raise**. The REPL converts exceptions to `Error: {e}`, subprocess helpers return formatted stderr, and the timeout wrappers return their timeout message verbatim. This uniformity is what makes the observation loop robust — the parser that scans for `<observation>` content never has to branch on exception types, and the LLM always receives a textual account of what went wrong.

The layered failure taxonomy the agent can encounter:

| Failure class | Produced by | Observation text pattern | Agent recovery behavior |
|---|---|---|---|
| Python exception | REPL `except` clause | `Error: {exception}` | Read traceback, fix code, re-execute |
| Subprocess failure | `run_r_code` / `run_bash_script` | `Error running R code:\n{stderr}` / `Error running Bash script (exit code N):` | Adjust script or dependencies |
| Tool call exception | timeout wrapper `("error", str(e))` tuple | `Error in execution: {message}` | Fix arguments, retry tool |
| Timeout | `run_with_timeout` / `timed_func` | `ERROR: Code execution timed out after N seconds...` | Decompose task or simplify inputs |
| Empty result | wrapper queue-empty branch | `Error: Execution completed but no result was returned` | Re-run with explicit `print()` |

The interaction between sandbox design and prompt design is worth noting: the system prompt's insistence that the agent "SAVE THE OUTPUT and PRINT OUT the result" exists precisely because the REPL's stdout capture is the *only* channel from executed code back to the conversation — a computed value that is never printed is invisible to the agent, even though it persists in `_persistent_namespace`. This coupling between the persistence mechanism and the observation channel is covered further in [Prompt Design and Self-Critique](12-prompt-design-and-self-critique).

Sources: [support_tools.py](biomni/tool/support_tools.py#L37-L41), [utils.py](biomni/utils.py#L235-L242), [utils.py](biomni/utils.py#L48-L53), [react.py](biomni/agent/react.py#L134-L142), [a1.py](biomni/agent/a1.py#L1135-L1137)

## Where to Go Next

The sandbox is one pillar of the agent framework; its behavior is best understood alongside the loops that drive it. [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow) details the graph nodes that invoke the executors, and [ReAct Reasoning Loop](10-react-reasoning-loop) covers the tool-wrapped variant this page compared against. For the prompt-side contract (the `<execute>`/`<solution>` discipline and self-critique), see [Prompt Design and Self-Critique](12-prompt-design-and-self-critique). To adjust `timeout_seconds` across deployments, [Configuration System Reference](20-configuration-system-reference) documents the full `BiomniConfig` surface, and [Tool Registry and Descriptions](13-tool-registry-and-descriptions) explains where the tools being executed come from.