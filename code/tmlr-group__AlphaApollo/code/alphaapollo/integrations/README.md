# Integrations module map

Optional provider composition for AlphaDiana and AlphaHebe. Importing `alphaapollo.integrations` loads no optional provider.

| Provider | Start here | Responsibility |
| --- | --- | --- |
| AlphaDiana | [diana/schemas.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/integrations/diana/schemas.py) | Diana-dependent schema owners loaded only under explicit `--integration diana` export. |
| AlphaHebe optimization | [hebe/README.md](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/integrations/hebe/README.md) | Prompt and workflow [adapters/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/integrations/hebe/adapters), [config.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/integrations/hebe/config.py), [generation_sampling.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/integrations/hebe/generation_sampling.py), and [main.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/integrations/hebe/main.py). |
| AlphaHebe training export | [hebe/training_export.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/integrations/hebe/training_export.py) | Explicit, content-bound offline SFT projection of Apollo text trajectories. |

Diana owns prepared data and formal scoring; Hebe owns optimization runs and training execution.
See [cross-repository interfaces](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/architecture/interfaces.md#optional-diana-and-hebe-providers), [Hebe composition](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/guides/integrations/hebe/architecture.md), [trajectory-to-sft](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/guides/integrations/hebe/trajectory-to-sft.md), and [integration examples](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/examples/integrations/README.md).
