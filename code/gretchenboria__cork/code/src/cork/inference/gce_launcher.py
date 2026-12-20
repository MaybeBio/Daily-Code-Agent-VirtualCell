"""GCE native scale-to-zero launcher commands and GPU device-map offload guard (PLAN.md Phase 1).

Replaces SkyPilot with GCE control-plane enforced `--max-run-duration=4h` +
`--instance-termination-action=DELETE` + `--boot-disk-auto-delete` (L1 guardrail), paired
with account-wide `GPUS_ALL_REGIONS = 1` (L0 guardrail) and an immediate job-exit self-delete
trap so completed probes do not idle for the remainder of the 4-hour ceiling.
"""
from __future__ import annotations

from typing import Mapping


class CpuOffloadForbiddenError(RuntimeError):
    """Raised when accelerate/transformers spills any layer off CUDA onto CPU or disk."""


def assert_all_cuda_no_cpu_offload(hf_device_map: Mapping[str, object]) -> None:
    """Refuse to run if device_map='auto' spilled any submodule to CPU/disk (PLAN.md Phase 1)."""
    if not hf_device_map:
        raise CpuOffloadForbiddenError("Empty hf_device_map; cannot verify all-CUDA residency")
    non_cuda: dict[str, object] = {}
    for module_name, dev in hf_device_map.items():
        dev_str = str(dev).lower()
        if not (dev_str.isdigit() or dev_str.startswith("cuda")):
            non_cuda[module_name] = dev
    if non_cuda:
        raise CpuOffloadForbiddenError(
            f"Silent CPU/disk offload detected on layers {non_cuda}! "
            "Refusing to run 10-50x slower at full GPU hourly rate."
        )


def build_gce_l4_probe_command(
    *,
    project_id: str = "gde-testing-505317",
    zone: str = "us-central1-a",
    instance_name: str = "cork-l4-probe",
    max_run_duration: str = "4h",
    spot: bool = False,
) -> tuple[str, ...]:
    """Return exact gcloud CLI argv with server-side L1 auto-DELETE lifetime enforcement."""
    cmd = [
        "gcloud",
        "compute",
        "instances",
        "create",
        instance_name,
        f"--project={project_id}",
        f"--zone={zone}",
        "--machine-type=g2-standard-8",
        "--accelerator=type=nvidia-l4,count=1",
        "--image-family=common-cu123",
        "--image-project=deeplearning-platform-release",
        "--boot-disk-size=200GB",
        "--boot-disk-auto-delete",
        "--no-address",
        f"--max-run-duration={max_run_duration}",
        "--instance-termination-action=DELETE",
        "--labels=app=cork",
    ]
    if spot:
        cmd.append("--provisioning-model=SPOT")
    return tuple(cmd)


def build_worker_self_shutdown_wrapper(gcs_output_uri: str, worker_cli: str) -> str:
    """Wrap remote probe execution so the VM syncs outputs to GCS and powers off immediately."""
    return (
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        "trap 'gcloud storage cp -r /tmp/cork-out/* "
        f"{gcs_output_uri}/ || true; sudo poweroff' EXIT\n"
        "mkdir -p /tmp/cork-out\n"
        f"{worker_cli}\n"
    )
