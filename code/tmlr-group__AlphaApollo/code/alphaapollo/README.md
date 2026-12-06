# AlphaApollo module map

| Owner | Responsibility |
| --- | --- |
| [execution.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/execution.py) | Public single-problem execution API (`execute_problem`, `EXECUTION_API_VERSION`). |
| [native_runtime.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/native_runtime.py) | Public native agent rollout API (`AlphaApolloAgentRuntime`, `NATIVE_RUNTIME_API_VERSION`). |
| [task_service/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/task_service/README.md) | Durable tasks, conversations, approvals, workers, events, and workbench API v1. |
| [reasoning/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/reasoning/README.md) | Native and external agent runtimes, model clients, search, and verification. |
| [workflows/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/workflows/README.md) | Workflow configuration, composition, resource setup, memory, execution, and reporting. |
| [tool_execution/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/tool_execution/README.md) | Tool grants, runtime sessions, episode workspaces, and environment bindings. |
| [domains/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/domains/README.md) | Domain-specific environments, tools, and runtimes (`bio`, `math`, `robotics`, `software`). |
| [records/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/records/README.md) | Messages, trajectories, artifacts, and workflow evidence records. |
| [integrations/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/integrations/README.md) | Optional provider bindings for AlphaDiana and AlphaHebe. |
| [prompts/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/prompts/README.md) | Shared prompt templates and domain prompt assets. |
| [configs/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/configs/README.md) | Packaged Hydra defaults and domain configuration groups. |

Use [installation](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/INSTALL.md), [implementation ownership](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/architecture/layout.md), and [cross-repository interfaces](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/architecture/interfaces.md).
Domain imports are lazy; callers import each capability from its canonical owner above.
Historical Python pickles and implementation-bound continuation use their original frozen environment.
