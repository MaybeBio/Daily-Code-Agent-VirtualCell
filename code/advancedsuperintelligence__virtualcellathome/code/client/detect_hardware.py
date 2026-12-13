#!/usr/bin/env python3
"""VirtualCellAtHome — Hardware-Aware Multi-Platform Capability Detector.

Fast, read-only, zero-GPU-allocation hardware probe that inspects NVIDIA CUDA
GPUs (via nvidia-smi, with metadata-only torch fallback), Apple Silicon unified
memory (via sysctl/platform on macOS), and CPU cores / system RAM across
Windows, macOS, and Linux.

Classifies any machine into one of 5 VirtualCellAtHome compute tiers so both
volunteers and AI coding agents know BEFORE downloading multi-GB weights what
this machine CAN and CANNOT run:
  - cuda_24gb_plus          (NVIDIA CUDA >= 24 GB VRAM — VERIFIED)
  - cuda_16gb_to_23gb       (NVIDIA CUDA 16-23 GB VRAM — VERIFIED)
  - apple_silicon_16gb_plus (Apple Silicon >= 16 GB unified RAM — COMMUNITY BETA)
  - cpu_16gb_plus           (CPU >= 16 GB RAM, no supported GPU — COMMUNITY BETA)
  - no_local_ml_hardware    (< 16 GB RAM & no supported GPU — NO-GPU FALLBACK)

Maintained by @advancedsuperintelligence.
License: 0BSD (code).
"""

from __future__ import annotations

import argparse
import ctypes
import importlib.util
import json
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

SCHEMA_ID = "vcah-hardware-profile-v1"
CLIENT_VERSION = "1.0"
DEFAULT_API_URL = "https://virtualcellathome.advancedsuperintelligence.workers.dev"

VALID_TIERS: tuple[str, ...] = (
    "cuda_24gb_plus",
    "cuda_16gb_to_23gb",
    "apple_silicon_16gb_plus",
    "cpu_16gb_plus",
    "no_local_ml_hardware",
)

# Thresholds in GiB (1 GiB = 1024 MiB) accounting for driver-reserved memory
# (e.g., RTX 4090 reports 24,564 MiB = 23.99 GiB; RTX 4060 Ti 16GB reports 16,380 MiB = 16.00 GiB).
CUDA_24GB_THRESHOLD_GIB = 23.5
CUDA_16GB_THRESHOLD_GIB = 15.5
RAM_16GB_THRESHOLD_GIB = 15.5


# ---------------------------------------------------------------------------
# Read-Only, Zero-GPU-Allocation Probes
# ---------------------------------------------------------------------------

def _run_cmd(cmd: list[str], timeout: float = 5.0) -> str | None:
    try:
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        if proc.returncode == 0 and proc.stdout:
            return proc.stdout.strip()
    except Exception:
        pass
    return None


def _find_nvidia_smi() -> str | None:
    found = shutil.which("nvidia-smi")
    if found:
        return found
    for candidate in (
        r"C:\Windows\System32\nvidia-smi.exe",
        r"C:\Program Files\NVIDIA Corporation\NVSMI\nvidia-smi.exe",
        "/usr/bin/nvidia-smi",
        "/usr/local/bin/nvidia-smi",
    ):
        if Path(candidate).exists():
            return candidate
    return None


def probe_nvidia_gpus(*, allow_torch_fallback: bool = True) -> list[dict[str, Any]]:
    """Detect NVIDIA GPUs and total VRAM without allocating any GPU memory."""
    gpus: list[dict[str, Any]] = []

    smi = _find_nvidia_smi()
    if smi:
        out = _run_cmd(
            [smi, "--query-gpu=name,memory.total", "--format=csv,noheader,nounits"],
            timeout=5.0,
        )
        if out:
            for line in out.splitlines():
                parts = [p.strip() for p in line.split(",")]
                if len(parts) < 2:
                    continue
                name = parts[0]
                try:
                    vram_mib = float(parts[1])
                except ValueError:
                    continue
                vram_gib = round(vram_mib / 1024.0, 2)
                gpus.append({
                    "name": name,
                    "vram_mib": round(vram_mib, 1),
                    "vram_gib": vram_gib,
                    "source": "nvidia-smi",
                })
            if gpus:
                return gpus

    # Metadata-only PyTorch fallback (only if nvidia-smi is unavailable; never allocates tensors)
    if allow_torch_fallback and importlib.util.find_spec("torch") is not None:
        try:
            import torch  # type: ignore

            if torch.cuda.is_available():
                count = int(torch.cuda.device_count())
                for idx in range(count):
                    props = torch.cuda.get_device_properties(idx)
                    total_bytes = int(props.total_memory)
                    vram_mib = total_bytes / (1024.0 ** 2)
                    gpus.append({
                        "name": str(props.name),
                        "vram_mib": round(vram_mib, 1),
                        "vram_gib": round(vram_mib / 1024.0, 2),
                        "source": "torch.cuda.get_device_properties",
                    })
        except Exception:
            pass

    return gpus


def probe_apple_silicon() -> dict[str, Any]:
    """Detect Apple Silicon chip and unified RAM on macOS via sysctl/platform."""
    is_macos = platform.system() == "Darwin"
    arch = (platform.machine() or "").lower()
    if not is_macos or arch not in ("arm64", "aarch64"):
        return {
            "is_apple_silicon": False,
            "chip": None,
            "unified_ram_gib": None,
        }

    chip = _run_cmd(["sysctl", "-n", "machdep.cpu.brand_string"], timeout=3.0) or "Apple Silicon (arm64)"
    mem_raw = _run_cmd(["sysctl", "-n", "hw.memsize"], timeout=3.0)
    unified_ram_gib: float | None = None
    if mem_raw:
        try:
            unified_ram_gib = round(int(mem_raw) / (1024.0 ** 3), 2)
        except ValueError:
            pass

    return {
        "is_apple_silicon": True,
        "chip": chip,
        "unified_ram_gib": unified_ram_gib,
    }


def probe_system_ram_gib() -> float:
    """Detect total physical system RAM in GiB across Windows, macOS, and Linux."""
    # 1. psutil (if installed)
    if importlib.util.find_spec("psutil") is not None:
        try:
            import psutil  # type: ignore

            return round(float(psutil.virtual_memory().total) / (1024.0 ** 3), 2)
        except Exception:
            pass

    sys_name = platform.system()

    # 2. Windows: kernel32 GlobalMemoryStatusEx (stdlib, instant, zero subprocess)
    if sys_name == "Windows":
        try:
            class _MEMORYSTATUSEX(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            stat = _MEMORYSTATUSEX()
            stat.dwLength = ctypes.sizeof(_MEMORYSTATUSEX)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(stat)):  # type: ignore[attr-defined]
                return round(float(stat.ullTotalPhys) / (1024.0 ** 3), 2)
        except Exception:
            pass

        # Fallback: PowerShell CIM query
        ps_out = _run_cmd(
            [
                "powershell",
                "-NoProfile",
                "-Command",
                "(Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory",
            ],
            timeout=5.0,
        )
        if ps_out:
            try:
                return round(float(ps_out.splitlines()[0].strip()) / (1024.0 ** 3), 2)
            except ValueError:
                pass

    # 3. macOS: sysctl hw.memsize
    if sys_name == "Darwin":
        mem_raw = _run_cmd(["sysctl", "-n", "hw.memsize"], timeout=3.0)
        if mem_raw:
            try:
                return round(int(mem_raw) / (1024.0 ** 3), 2)
            except ValueError:
                pass

    # 4. Linux / POSIX: /proc/meminfo
    proc_mem = Path("/proc/meminfo")
    if proc_mem.exists():
        try:
            for line in proc_mem.read_text(encoding="utf-8", errors="replace").splitlines():
                if line.startswith("MemTotal:"):
                    parts = line.split()
                    if len(parts) >= 2:
                        kb = float(parts[1])
                        return round(kb / (1024.0 ** 2), 2)
        except Exception:
            pass

    # 5. POSIX sysconf fallback
    if hasattr(os, "sysconf"):
        try:
            pages = os.sysconf("SC_PHYS_PAGES")
            page_size = os.sysconf("SC_PAGE_SIZE")
            if isinstance(pages, int) and isinstance(page_size, int) and pages > 0 and page_size > 0:
                return round((pages * page_size) / (1024.0 ** 3), 2)
        except Exception:
            pass

    return 0.0


def probe_cpu_brand() -> str:
    """Read human-readable CPU model string safely without heavy subprocesses."""
    sys_name = platform.system()
    if sys_name == "Darwin":
        out = _run_cmd(["sysctl", "-n", "machdep.cpu.brand_string"], timeout=3.0)
        if out:
            return out
    elif sys_name == "Windows":
        try:
            import winreg  # type: ignore

            with winreg.OpenKey(
                winreg.HKEY_LOCAL_MACHINE,
                r"HARDWARE\DESCRIPTION\System\CentralProcessor\0",
            ) as key:
                val, _ = winreg.QueryValueEx(key, "ProcessorNameString")
                if isinstance(val, str) and val.strip():
                    return val.strip()
        except Exception:
            pass
    elif sys_name == "Linux":
        cpuinfo = Path("/proc/cpuinfo")
        if cpuinfo.exists():
            try:
                for line in cpuinfo.read_text(encoding="utf-8", errors="replace").splitlines():
                    if line.lower().startswith("model name") and ":" in line:
                        val = line.split(":", 1)[1].strip()
                        if val:
                            return val
            except Exception:
                pass

    return platform.processor() or platform.machine() or "Unknown CPU"


def probe_installed_packages() -> dict[str, bool]:
    """Check presence of ML runtime packages via find_spec (zero imports, zero GPU init)."""
    names = (
        "torch",
        "transformers",
        "huggingface_hub",
        "numpy",
        "mlx",
        "mlx_lm",
        "llama_cpp",
        "psutil",
    )
    return {name: (importlib.util.find_spec(name) is not None) for name in names}


def detect_local_hardware(*, allow_torch_fallback: bool = True) -> dict[str, Any]:
    """Collect read-only local hardware facts with zero GPU allocation."""
    nvidia_gpus = probe_nvidia_gpus(allow_torch_fallback=allow_torch_fallback)
    apple = probe_apple_silicon()
    ram_gib = apple["unified_ram_gib"] if apple["unified_ram_gib"] is not None else probe_system_ram_gib()
    cpu_cores = os.cpu_count() or 1
    cpu_brand = apple["chip"] if apple["is_apple_silicon"] and apple["chip"] else probe_cpu_brand()

    primary_cuda = max(nvidia_gpus, key=lambda g: g["vram_gib"]) if nvidia_gpus else None

    return {
        "os": platform.system(),
        "os_release": platform.release(),
        "arch": platform.machine() or "unknown",
        "python_version": platform.python_version(),
        "cpu_brand": cpu_brand,
        "cpu_cores": cpu_cores,
        "system_ram_gib": ram_gib,
        "nvidia_gpus": nvidia_gpus,
        "primary_cuda_gpu": primary_cuda,
        "is_apple_silicon": bool(apple["is_apple_silicon"]),
        "apple_chip": apple["chip"],
        "unified_ram_gib": apple["unified_ram_gib"],
    }


def make_simulated_hardware(tier: str) -> tuple[dict[str, Any], dict[str, bool]]:
    """Build deterministic simulated hardware profiles for unit testing all 5 tiers."""
    if tier == "cuda_24gb_plus":
        gpu = {"name": "NVIDIA GeForce RTX 4090 (simulated)", "vram_mib": 24564.0, "vram_gib": 23.99, "source": "simulated"}
        hw = {
            "os": "Linux",
            "os_release": "6.8-simulated",
            "arch": "x86_64",
            "python_version": platform.python_version(),
            "cpu_brand": "AMD Ryzen 9 7950X (simulated)",
            "cpu_cores": 32,
            "system_ram_gib": 64.0,
            "nvidia_gpus": [gpu],
            "primary_cuda_gpu": gpu,
            "is_apple_silicon": False,
            "apple_chip": None,
            "unified_ram_gib": None,
        }
        pkgs = {"torch": True, "transformers": True, "huggingface_hub": True, "numpy": True, "mlx": False, "mlx_lm": False, "llama_cpp": False, "psutil": True}
        return hw, pkgs

    if tier == "cuda_16gb_to_23gb":
        gpu = {"name": "NVIDIA GeForce RTX 4060 Ti 16GB (simulated)", "vram_mib": 16380.0, "vram_gib": 16.0, "source": "simulated"}
        hw = {
            "os": "Windows",
            "os_release": "11-simulated",
            "arch": "AMD64",
            "python_version": platform.python_version(),
            "cpu_brand": "Intel Core i7-13700K (simulated)",
            "cpu_cores": 24,
            "system_ram_gib": 32.0,
            "nvidia_gpus": [gpu],
            "primary_cuda_gpu": gpu,
            "is_apple_silicon": False,
            "apple_chip": None,
            "unified_ram_gib": None,
        }
        pkgs = {"torch": True, "transformers": True, "huggingface_hub": True, "numpy": True, "mlx": False, "mlx_lm": False, "llama_cpp": False, "psutil": True}
        return hw, pkgs

    if tier == "apple_silicon_16gb_plus":
        hw = {
            "os": "Darwin",
            "os_release": "24.0-simulated",
            "arch": "arm64",
            "python_version": platform.python_version(),
            "cpu_brand": "Apple M3 Pro (simulated)",
            "cpu_cores": 12,
            "system_ram_gib": 36.0,
            "nvidia_gpus": [],
            "primary_cuda_gpu": None,
            "is_apple_silicon": True,
            "apple_chip": "Apple M3 Pro (simulated)",
            "unified_ram_gib": 36.0,
        }
        pkgs = {"torch": False, "transformers": False, "huggingface_hub": True, "numpy": True, "mlx": False, "mlx_lm": False, "llama_cpp": False, "psutil": False}
        return hw, pkgs

    if tier == "cpu_16gb_plus":
        hw = {
            "os": "Windows",
            "os_release": "11-simulated",
            "arch": "AMD64",
            "python_version": platform.python_version(),
            "cpu_brand": "AMD Ryzen 7 7840U (simulated)",
            "cpu_cores": 16,
            "system_ram_gib": 32.0,
            "nvidia_gpus": [],
            "primary_cuda_gpu": None,
            "is_apple_silicon": False,
            "apple_chip": None,
            "unified_ram_gib": None,
        }
        pkgs = {"torch": False, "transformers": False, "huggingface_hub": False, "numpy": True, "mlx": False, "mlx_lm": False, "llama_cpp": False, "psutil": True}
        return hw, pkgs

    if tier == "no_local_ml_hardware":
        hw = {
            "os": "Linux",
            "os_release": "6.6-simulated",
            "arch": "x86_64",
            "python_version": platform.python_version(),
            "cpu_brand": "Intel Core i5 Laptop CPU (simulated)",
            "cpu_cores": 4,
            "system_ram_gib": 8.0,
            "nvidia_gpus": [],
            "primary_cuda_gpu": None,
            "is_apple_silicon": False,
            "apple_chip": None,
            "unified_ram_gib": None,
        }
        pkgs = {"torch": False, "transformers": False, "huggingface_hub": False, "numpy": False, "mlx": False, "mlx_lm": False, "llama_cpp": False, "psutil": False}
        return hw, pkgs

    raise ValueError(f"Unsupported simulation tier: {tier!r}. Choose from: {', '.join(VALID_TIERS)}")


# ---------------------------------------------------------------------------
# Tier Classification & Capability Matrix
# ---------------------------------------------------------------------------

def classify_hardware_tier(hw: dict[str, Any]) -> str:
    """Classify detected hardware into one of the 5 canonical VirtualCellAtHome tiers."""
    primary_cuda = hw.get("primary_cuda_gpu")
    max_vram_gib = float(primary_cuda.get("vram_gib", 0.0)) if isinstance(primary_cuda, dict) else 0.0
    ram_gib = float(hw.get("system_ram_gib") or 0.0)
    is_apple_silicon = bool(hw.get("is_apple_silicon"))

    if max_vram_gib >= CUDA_24GB_THRESHOLD_GIB:
        return "cuda_24gb_plus"
    if max_vram_gib >= CUDA_16GB_THRESHOLD_GIB:
        return "cuda_16gb_to_23gb"
    if is_apple_silicon and ram_gib >= RAM_16GB_THRESHOLD_GIB:
        return "apple_silicon_16gb_plus"
    if ram_gib >= RAM_16GB_THRESHOLD_GIB:
        return "cpu_16gb_plus"
    return "no_local_ml_hardware"


def build_capability_report(
    hw: dict[str, Any],
    packages: dict[str, bool],
    *,
    simulated: bool = False,
    api_url: str = DEFAULT_API_URL,
) -> dict[str, Any]:
    """Build complete human + AI-agent capability profile from hardware facts."""
    api_base = api_url.rstrip("/")
    feedback_url = f"{api_base}/feedback"
    tier = classify_hardware_tier(hw)

    if tier == "cuda_24gb_plus":
        tier_label = "NVIDIA CUDA (>= 24 GB VRAM)"
        verification_status = "VERIFIED"
        needs_tester = False
        tester_callout = None
        runtime_precision = "pytorch-bf16"
        can_run = [
            {
                "workload": "Tier 1 Speedrun (2-Step Logit Screen)",
                "runtime_precision": "pytorch-bf16",
                "status": "VERIFIED",
                "details": "Batch=4 (~1,980 drugs/hr on RTX 4090) via client/virtualcell_worker.py --mode logit-screen.",
            },
            {
                "workload": "Tier 2 Full 8,192-Token Decoder",
                "runtime_precision": "pytorch-bf16",
                "status": "VERIFIED",
                "details": "Lossless sign-token speculative decoding (Batch=4 lease; inference sub-batch capped cleanly for 24 GB KV stability).",
            },
            {
                "workload": "Custom Per-Line Baselines & PDAC Panels",
                "runtime_precision": "pytorch-bf16",
                "status": "VERIFIED",
                "details": "Full support for A549, K562, PANC-1, MIA PaCa-2, AsPC-1, and A-427 verified SHA-256 baselines.",
            },
            {
                "workload": "Zero-GPU External Dataset Packing",
                "runtime_precision": "cpu-packer",
                "status": "VERIFIED",
                "details": "Pack & upload external CSV/TSV/JSON/JSONL screens via client/pack_screen_block.py.",
            },
        ]
        cannot_run = [
            "No core VirtualCellAtHome workloads are blocked on this GPU (keep Full 8K inference sub-batch <= 2 with activate_past_recording() on 24 GB cards to avoid PCIe VRAM paging)."
        ]
        recommended_commands = [
            f"python client/virtualcell_worker.py --mode logit-screen --duration 10m --batch-size 4 --api-url {api_base} --handle <YOUR_HANDLE>",
            f"python client/virtualcell_worker.py --batch-size 4 --api-url {api_base} --handle <YOUR_HANDLE>",
        ]
        agent_guidance = (
            "Tell the user their NVIDIA >= 24 GB GPU unlocks FULL VirtualCellAtHome capabilities "
            "(VERIFIED pytorch-bf16: Tier 1 Speedrun at Batch=4 ~1,980 drugs/hr, Tier 2 Full 8K Decoder, "
            "and custom per-line/PDAC panels). Ask for their public handle and whether they want a 10m/1h/overnight "
            "Speedrun or a Full 8K batch before launching client/virtualcell_worker.py."
        )

    elif tier == "cuda_16gb_to_23gb":
        tier_label = "NVIDIA CUDA (16-23 GB VRAM)"
        verification_status = "VERIFIED"
        needs_tester = False
        tester_callout = None
        runtime_precision = "pytorch-bf16"
        can_run = [
            {
                "workload": "Tier 1 Speedrun (2-Step Logit Screen)",
                "runtime_precision": "pytorch-bf16",
                "status": "VERIFIED",
                "details": "Batch=1-2 via client/virtualcell_worker.py --mode logit-screen --batch-size 2.",
            },
            {
                "workload": "Tier 2 Full 8,192-Token Decoder",
                "runtime_precision": "pytorch-bf16",
                "status": "VERIFIED",
                "details": "Batch=1-2 with lossless sign-token speculative decoding in native bf16.",
            },
            {
                "workload": "Custom Per-Line Baselines & PDAC Panels",
                "runtime_precision": "pytorch-bf16",
                "status": "VERIFIED",
                "details": "Full support for A549, K562, PANC-1, MIA PaCa-2, AsPC-1, and A-427 baselines.",
            },
        ]
        cannot_run = [
            "High-concurrency Batch=4 or Batch=8 Full 8K decoding (requires >= 24 GB VRAM; use --batch-size 1 or 2 to avoid OOM/PCIe paging)."
        ]
        recommended_commands = [
            f"python client/virtualcell_worker.py --mode logit-screen --duration 10m --batch-size 2 --api-url {api_base} --handle <YOUR_HANDLE>",
            f"python client/virtualcell_worker.py --batch-size 2 --api-url {api_base} --handle <YOUR_HANDLE>",
        ]
        agent_guidance = (
            "Tell the user their NVIDIA 16-23 GB GPU unlocks VERIFIED pytorch-bf16 Tier 1 Speedrun (Batch=1-2) "
            "and Tier 2 Full 8K Decoder (Batch=1-2). Keep --batch-size 1 or 2 to fit cleanly inside VRAM."
        )

    elif tier == "apple_silicon_16gb_plus":
        tier_label = "Apple Silicon Mac (>= 16 GB Unified RAM)"
        verification_status = "COMMUNITY BETA — NEEDS FIRST MAC TESTER"
        needs_tester = True
        tester_callout = (
            "NEEDS FIRST MAC TESTER: This MLX backend is implemented for Apple Silicon volunteers but has NOT yet "
            "been parity-verified on real Apple Silicon hardware against canonical pytorch-bf16. Please run the "
            "1-drug Panobinostat 0.5 uM (A549) canary benchmark first and share the report at "
            f"{feedback_url}."
        )
        runtime_precision = "mlx-8bit-ple-safe"
        can_run = [
            {
                "workload": "Tier 1 Speedrun (2-Step Logit Screen — MLX)",
                "runtime_precision": "mlx-8bit-ple-safe",
                "status": "COMMUNITY BETA — NEEDS FIRST MAC TESTER",
                "details": "Portable runner client/speedrun_portable.py --backend mlx using PLE-safe 8-bit MLX (pratikgx/cellgemma-e4b-MLX-8bit).",
            },
            {
                "workload": "Optional Slower Tier 2 Full 8K Decoder (MLX)",
                "runtime_precision": "mlx-8bit-ple-safe",
                "status": "COMMUNITY BETA — NEEDS FIRST MAC TESTER",
                "details": "Possible with PLE-safe 8-bit MLX (keeping embeddings, Gemma 4 Per-Layer Embeddings, and layer norms in bf16), slower than CUDA.",
            },
            {
                "workload": "No-GPU Google Space Hosted Runs (A549, <= 1,024 tok)",
                "runtime_precision": "hosted-zerogpu-1024tok",
                "status": "VERIFIED",
                "details": f"Zero local download via POST {api_base}/api/hosted-run or {api_base}/studio.",
            },
            {
                "workload": "Zero-GPU External Dataset Packing",
                "runtime_precision": "cpu-packer",
                "status": "VERIFIED",
                "details": "Pack & upload external CSV/TSV/JSON/JSONL screens via client/pack_screen_block.py.",
            },
        ]
        cannot_run = [
            "Official NVIDIA CUDA worker (client/virtualcell_worker.py requires CUDA >= 16 GB VRAM).",
            "Naive 4-bit/8-bit quantizations that quantize Gemma 4 Per-Layer Embeddings (PLE) or break single-token gene vocabulary.",
        ]
        recommended_commands = [
            "pip install mlx mlx-lm numpy huggingface-hub",
            f"python client/speedrun_portable.py --backend mlx --canary-only --api-url {api_base}",
            f"python client/speedrun_portable.py --backend mlx --duration 10m --api-url {api_base} --handle <YOUR_HANDLE>",
        ]
        agent_guidance = (
            "Tell the user clearly BEFORE downloading weights: this Apple Silicon Mac (>= 16 GB unified RAM) "
            "unlocks COMMUNITY BETA Tier 1 Speedrun via client/speedrun_portable.py --backend mlx "
            "(runtime_precision=mlx-8bit-ple-safe) and optional slower Tier 2 Full 8K, AND that VirtualCellAtHome "
            "explicitly needs its first Apple Silicon volunteer tester to run the Panobinostat 0.5 uM (A549) "
            f"canary benchmark (--canary-only) and verify parity against pytorch-bf16, then report via {feedback_url}."
        )

    elif tier == "cpu_16gb_plus":
        tier_label = "CPU-Only (>= 16 GB System RAM, No >= 16 GB CUDA GPU)"
        verification_status = "COMMUNITY BETA — NEEDS FIRST CPU TESTER"
        needs_tester = True
        tester_callout = (
            "NEEDS FIRST CPU TESTER: This llama.cpp CPU backend is implemented for volunteer testing (~15-45s/drug) "
            "but has NOT yet been parity-verified on real CPU hardware against canonical pytorch-bf16. Requires a "
            "GGUF with ~20k gene tokens retyped to USER_DEFINED and ffn_down kept in bf16. Please run --canary-only "
            f"first and report results at {feedback_url}."
        )
        runtime_precision = "llamacpp-q8-bf16ffn"
        can_run = [
            {
                "workload": "Tier 1 Speedrun Small Blocks / Single Runs (llama.cpp CPU)",
                "runtime_precision": "llamacpp-q8-bf16ffn",
                "status": "COMMUNITY BETA — NEEDS FIRST CPU TESTER",
                "details": "~15-45s/drug via client/speedrun_portable.py --backend llamacpp (requires USER_DEFINED gene tokens + bf16 ffn_down GGUF).",
            },
            {
                "workload": "No-GPU Google Space Hosted Runs (A549, <= 1,024 tok)",
                "runtime_precision": "hosted-zerogpu-1024tok",
                "status": "VERIFIED",
                "details": f"Instant hosted A549 runs via POST {api_base}/api/hosted-run or {api_base}/studio.",
            },
            {
                "workload": "Queue Run Requests for Volunteer CUDA GPUs",
                "runtime_precision": "pytorch-bf16 (remote)",
                "status": "VERIFIED",
                "details": f"Submit any verified drug/gene/cell-line experiment at {api_base}/run.",
            },
            {
                "workload": "Zero-GPU External Dataset Packing",
                "runtime_precision": "cpu-packer",
                "status": "VERIFIED",
                "details": "Pack & upload external CSV/TSV/JSON/JSONL screens via client/pack_screen_block.py.",
            },
        ]
        cannot_run = [
            "Official NVIDIA CUDA worker (client/virtualcell_worker.py requires CUDA >= 16 GB VRAM).",
            "Full 8,192-token Stage 1+2 decoding locally on CPU (too slow; submit at /run for volunteer CUDA GPUs instead).",
            "Unpatched GGUF files without USER_DEFINED gene tokens or bf16 ffn_down (will split MYC or produce Q8_0 NaNs).",
        ]
        recommended_commands = [
            "pip install llama-cpp-python numpy",
            f"python client/speedrun_portable.py --backend llamacpp --model-path <PATH_TO_PLE_SAFE_GGUF> --canary-only --api-url {api_base}",
            f"python client/speedrun_portable.py --backend llamacpp --model-path <PATH_TO_PLE_SAFE_GGUF> --max-drugs 10 --api-url {api_base} --handle <YOUR_HANDLE>",
        ]
        agent_guidance = (
            "Tell the user clearly BEFORE downloading weights: this machine has >= 16 GB RAM but no >= 16 GB CUDA GPU. "
            "It can run COMMUNITY BETA CPU Tier 1 Speedrun small blocks/single runs (~15-45s/drug) via "
            "client/speedrun_portable.py --backend llamacpp (llamacpp-q8-bf16ffn — NEEDS FIRST CPU TESTER), OR use "
            "instant No-GPU Google Space hosted runs (A549, <= 1,024 tok via /api/hosted-run) and /run requests. "
            f"Encourage running --canary-only first and reporting parity feedback at {feedback_url}."
        )

    else:  # no_local_ml_hardware
        tier_label = "No Local ML Hardware (< 16 GB RAM & No Supported GPU)"
        verification_status = "NO-GPU FALLBACK"
        needs_tester = False
        tester_callout = None
        runtime_precision = "hosted-zerogpu-1024tok"
        can_run = [
            {
                "workload": "No-GPU Google Space Hosted Runs (A549, <= 1,024 tok)",
                "runtime_precision": "hosted-zerogpu-1024tok",
                "status": "VERIFIED",
                "details": f"Run verified A549 drug perturbations with zero local GPU via POST {api_base}/api/hosted-run or {api_base}/studio.",
            },
            {
                "workload": "Submit Custom Run Requests for Volunteer GPUs",
                "runtime_precision": "pytorch-bf16 (remote)",
                "status": "VERIFIED",
                "details": f"Queue Speedrun or Full 8K experiments across A549, K562, and PDAC lines at {api_base}/run.",
            },
            {
                "workload": "Free Cloud GPUs (Kaggle / Google Colab)",
                "runtime_precision": "pytorch-bf16",
                "status": "VERIFIED",
                "details": "Run client/virtualcell_worker.py on a free >= 16 GB cloud CUDA GPU (Colab L4/A100 or Kaggle GPU).",
            },
            {
                "workload": "Zero-GPU Dataset Packing & Atlas Exploration",
                "runtime_precision": "cpu-packer",
                "status": "VERIFIED",
                "details": f"Use client/pack_screen_block.py locally or explore {api_base}/atlas, /findings, and /coverage.",
            },
        ]
        cannot_run = [
            "Local google/cellgemma-e4b inference (requires >= 16 GB NVIDIA CUDA VRAM, >= 16 GB Apple Silicon unified RAM, or >= 16 GB system RAM).",
            "Do NOT download multi-GB CellGemma model checkpoints onto this machine.",
        ]
        recommended_commands = [
            f"Open {api_base}/run to submit an experiment to volunteer CUDA GPUs",
            f"POST {api_base}/api/hosted-run with {{\"drug\":\"Panobinostat\",\"dose\":\"0.5\",\"cell_context\":\"A549\",\"max_new_tokens\":512}}",
        ]
        agent_guidance = (
            "Tell the user clearly in plain English: this machine has < 16 GB RAM and no supported ML GPU, so it "
            "CANNOT run google/cellgemma-e4b locally — do NOT download multi-GB model weights. Instead, offer: "
            f"(1) No-GPU Google Space hosted runs (A549, <= 1,024 tok via POST {api_base}/api/hosted-run), "
            f"(2) submitting run requests at {api_base}/run for volunteer GPUs, or (3) running on free Kaggle/Colab GPUs."
        )

    return {
        "schema": SCHEMA_ID,
        "client_version": CLIENT_VERSION,
        "simulated": simulated,
        "tier": tier,
        "tier_label": tier_label,
        "verification_status": verification_status,
        "needs_community_tester": needs_tester,
        "tester_callout": tester_callout,
        "recommended_runtime_precision": runtime_precision,
        "hardware": hw,
        "packages": packages,
        "can_run": can_run,
        "cannot_run": cannot_run,
        "recommended_commands": recommended_commands,
        "agent_guidance": agent_guidance,
        "api_url": api_base,
        "feedback_url": feedback_url,
    }


# ---------------------------------------------------------------------------
# Human-Readable Report Renderer
# ---------------------------------------------------------------------------

def format_human_report(report: dict[str, Any]) -> str:
    hw = report["hardware"]
    lines: list[str] = []

    header_suffix = " [SIMULATED]" if report.get("simulated") else ""
    lines.append("=" * 78)
    lines.append(f"VirtualCellAtHome — Hardware Capability Check{header_suffix}")
    lines.append("=" * 78)
    lines.append(f"Tier                : {report['tier']}  ({report['tier_label']})")
    lines.append(f"Status              : {report['verification_status']}")
    lines.append(f"Runtime Precision   : {report['recommended_runtime_precision']}")
    lines.append("-" * 78)
    lines.append("Detected Hardware (read-only, zero GPU memory allocated):")
    lines.append(f"  OS / Arch         : {hw.get('os')} {hw.get('os_release')} ({hw.get('arch')}) | Python {hw.get('python_version')}")
    lines.append(f"  CPU               : {hw.get('cpu_brand')} ({hw.get('cpu_cores')} logical cores)")
    ram_label = "Unified RAM" if hw.get("is_apple_silicon") else "System RAM"
    lines.append(f"  {ram_label:<18}: {hw.get('system_ram_gib', 0.0):.2f} GiB")

    gpus = hw.get("nvidia_gpus") or []
    if gpus:
        for i, g in enumerate(gpus):
            lines.append(f"  NVIDIA GPU #{i:<6}: {g['name']} — {g['vram_gib']:.2f} GiB ({g['vram_mib']:.0f} MiB) via {g['source']}")
    elif hw.get("is_apple_silicon"):
        lines.append(f"  Accelerator       : {hw.get('apple_chip')} (Apple Silicon Metal / MLX)")
    else:
        lines.append("  NVIDIA GPU        : None detected")

    pkgs = report.get("packages") or {}
    installed = [k for k, v in pkgs.items() if v]
    missing = [k for k, v in pkgs.items() if not v]
    lines.append(f"  Packages Found    : {', '.join(installed) if installed else 'none'}")
    lines.append(f"  Packages Absent   : {', '.join(missing) if missing else 'none'}")

    if report.get("tester_callout"):
        lines.append("-" * 78)
        lines.append("[COMMUNITY BETA CALLOUT]")
        lines.append(f"  {report['tester_callout']}")

    lines.append("-" * 78)
    lines.append("What You CAN Run on This Machine:")
    for item in report["can_run"]:
        lines.append(f"  [YES] {item['workload']}  [{item['runtime_precision']} | {item['status']}]")
        lines.append(f"        {item['details']}")

    lines.append("-" * 78)
    lines.append("What You CANNOT (or Should Not) Run Locally:")
    for item in report["cannot_run"]:
        lines.append(f"  [NO]  {item}")

    lines.append("-" * 78)
    lines.append("Recommended Next Steps:")
    for cmd in report["recommended_commands"]:
        lines.append(f"  $ {cmd}")

    lines.append("-" * 78)
    lines.append("AI Coding Agent Guidance:")
    lines.append(f"  {report['agent_guidance']}")
    lines.append("=" * 78)
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI Entrypoint
# ---------------------------------------------------------------------------

def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "VirtualCellAtHome zero-GPU-allocation hardware detector. "
            "Reports detected hardware, capability tier, what you CAN and CANNOT run, "
            "and recommended next commands."
        )
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit clean machine-readable JSON output.",
    )
    parser.add_argument(
        "--simulate",
        choices=list(VALID_TIERS),
        default=None,
        help="Simulate a specific hardware tier for testing without probing local hardware.",
    )
    parser.add_argument(
        "--api-url",
        default=DEFAULT_API_URL,
        help=f"VirtualCellAtHome control-plane API base URL (default: {DEFAULT_API_URL}).",
    )
    parser.add_argument(
        "--no-torch-fallback",
        action="store_true",
        help="Skip importing torch even if nvidia-smi is unavailable.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    if args.simulate:
        hw, pkgs = make_simulated_hardware(args.simulate)
        simulated = True
    else:
        hw = detect_local_hardware(allow_torch_fallback=not args.no_torch_fallback)
        pkgs = probe_installed_packages()
        simulated = False

    report = build_capability_report(
        hw,
        pkgs,
        simulated=simulated,
        api_url=args.api_url,
    )

    if args.json:
        print(json.dumps(report, indent=2, ensure_ascii=False))
    else:
        print(format_human_report(report))


if __name__ == "__main__":
    main()
