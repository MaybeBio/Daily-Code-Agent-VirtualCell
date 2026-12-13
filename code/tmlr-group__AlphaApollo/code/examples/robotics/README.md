# Robotics Examples

Runnable Hydra configs, optional sidecar services, and Vulkan helpers for **Robokit** on RoboDojo.

## Documentation

All documentation lives under [`docs/domains/robotics/`](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/robotics/README.md):

- [Overview & Design Principles](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/robotics/README.md)
- [Setup, Datasets, Sidecars & Recipes](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/robotics/setup.md)
- [Technical Guide (Primitives, Workspace, Skills & Workflow)](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/robotics/guide.md)
- [Evaluation Protocol](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/robotics/eval_setting.md) · [Results](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/robotics/results.md)

## Quick Launch

```bash
python -m alphaapollo.workflows.robotics \
  --config examples/robotics/configs/runs/robodojo_default_toolset_programs_single_view_vla_skills_workflow_gpt.yaml
```

See [setup.md](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/domains/robotics/setup.md#start-here--canonical-recipes) for the full recipe matrix, environment variables, and optional sidecar setup.

## Directory Layout

- `configs/runs/`: runnable YAML recipes (smoke tests, standalone core, ablations, full Robokit).
- `configs/pi/`: Pi Coding Agent settings matching compaction defaults.
- `services/single_view_locate.py`: optional MoGe-2 single-view 3D `locate` sidecar.
- `vulkan_clamp_layer/`: optional per-user Vulkan layer for Isaac Sim 5.1 driver compatibility.
