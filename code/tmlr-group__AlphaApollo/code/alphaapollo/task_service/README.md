# Task service module map

Durable task execution, conversation state, approvals, and the versioned workbench API consumed by Core GUI.

| Owner | Responsibility |
| --- | --- |
| [api.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/task_service/api.py) | Versioned `/api/v1` resource reads, mutations, and `WORKBENCH_API_VERSION`. |
| [service.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/task_service/service.py) | Shared service owner and composition of task, conversation, and model operations. |
| [tasks/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/task_service/tasks) | Task admission, workers, progress, approvals, recovery, verification, and task resources. |
| [conversations/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/task_service/conversations) | Conversation indexes, inputs, canonical history reuse, context, project notes, and explicit setup transitions. |
| [models/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/task_service/models) | Registered local models, process lifecycle, observations, token counting, and model resources. |
| [storage.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/task_service/storage.py), [display_data.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/task_service/display_data.py), [errors.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/task_service/errors.py) | Shared bounded I/O, display formatting, and request errors. |
| [migrate.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/task_service/migrate.py) | Public offline state-copy command. |

Importing `alphaapollo.task_service` acquires no resources. HTTP serving, authentication, and UI assets stay in Core GUI; see [cross-repository interfaces](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/architecture/interfaces.md#workbench-service) and the [workbench guide](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/guides/environments/alpha-workbench.md).
