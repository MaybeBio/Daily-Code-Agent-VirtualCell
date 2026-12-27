"""Cross-platform hardware detection (CUDA / Apple Silicon MPS / CPU) and safe AMP helpers."""

from __future__ import annotations

import gc
import os
import platform
import subprocess
from contextlib import nullcontext
from dataclasses import asdict, dataclass
from typing import Any

import torch


@dataclass
class HardwareProfile:
    os_name: str
    arch: str
    device: str  # "cuda" | "mps" | "cpu"
    device_name: str
    vram_gb: float
    system_ram_gb: float
    cpu_count: int
    supports_bf16: bool
    recommended_tier: str  # "large" | "base" | "light"
    recommended_batch_size: int
    recommended_ollama_model: str | None
    notes: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _detect_system_ram_gb() -> float:
    sys_name = platform.system()
    try:
        if sys_name == "Windows":
            import ctypes

            class MEMORYSTATUSEX(ctypes.Structure):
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

            stat = MEMORYSTATUSEX()
            stat.dwLength = ctypes.sizeof(MEMORYSTATUSEX)
            ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(stat))
            return round(stat.ullTotalPhys / (1024**3), 1)
        if sys_name == "Darwin":
            for sysctl_bin in ("/usr/sbin/sysctl", "sysctl"):
                try:
                    out = subprocess.check_output([sysctl_bin, "-n", "hw.memsize"], text=True, timeout=2).strip()
                    return round(int(out) / (1024**3), 1)
                except Exception:
                    continue
        if hasattr(os, "sysconf"):
            pages = os.sysconf("SC_PHYS_PAGES")
            page_size = os.sysconf("SC_PAGE_SIZE")
            return round((pages * page_size) / (1024**3), 1)
    except Exception:
        pass
    return 16.0


def _detect_apple_chip_name(arch: str) -> str:
    for sysctl_bin in ("/usr/sbin/sysctl", "sysctl"):
        try:
            brand = subprocess.check_output(
                [sysctl_bin, "-n", "machdep.cpu.brand_string"], text=True, timeout=2
            ).strip()
            if brand:
                return f"{brand} (MPS)"
        except Exception:
            continue
    return f"Apple Silicon MPS ({arch})"


def detect_hardware(prefer_device: str | None = None) -> HardwareProfile:
    os_name = platform.system()
    arch = platform.machine()
    cpu_count = os.cpu_count() or 4
    ram_gb = _detect_system_ram_gb()

    cuda_avail = False
    if torch.cuda.is_available() and torch.cuda.device_count() > 0:
        try:
            _ = torch.cuda.get_device_properties(0)
            cuda_avail = True
        except Exception:
            cuda_avail = False
    mps_avail = False
    if getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
        try:
            _ = torch.zeros(1, device="mps")
            mps_avail = True
        except Exception:
            mps_avail = False

    if prefer_device in {"cuda", "mps", "cpu"}:
        device = prefer_device
        if device == "cuda" and not cuda_avail:
            device = "mps" if mps_avail else "cpu"
        elif device == "mps" and not mps_avail:
            device = "cpu"
    else:
        if cuda_avail:
            device = "cuda"
        elif mps_avail:
            device = "mps"
        else:
            device = "cpu"

    if device == "cuda":
        props = torch.cuda.get_device_properties(0)
        device_name = props.name
        vram_gb = round(props.total_memory / (1024**3), 2)
        supports_bf16 = bool(torch.cuda.is_bf16_supported())
        if vram_gb >= 7.5:
            tier = "base"
            bs = 48
        elif vram_gb >= 5.5:
            tier = "base"
            bs = 32
        else:
            tier = "light"
            bs = 24
        ollama_rec = "qwen2.5:32b" if ram_gb >= 28 else ("qwen2.5:14b" if ram_gb >= 15 else "qwen2.5:7b")
        notes = f"CUDA GPU 加速 ({'BF16' if supports_bf16 else 'FP16'} AMP + SDPA；默认帕累托最优 Base 档位，亦支持手动切换 Large)"
    elif device == "mps":
        device_name = _detect_apple_chip_name(arch)
        vram_gb = ram_gb  # Unified memory
        supports_bf16 = False
        if ram_gb >= 16.0:
            tier = "base"
            bs = 32
            ollama_rec = "qwen2.5:7b"
            notes = "Apple Silicon 统一内存 >= 16GB，推荐 Base 模型 + MPS 推理（禁用 CUDA autocast）"
        else:
            tier = "light"
            bs = 16
            ollama_rec = None
            notes = "Apple Silicon 紧凑统一内存，自动匹配 Light 模型与离线 Marker 知识库"
    else:
        device_name = f"CPU ({platform.processor() or arch})"
        vram_gb = 0.0
        supports_bf16 = False
        tier = "light"
        bs = 16
        ollama_rec = "qwen2.5:7b" if ram_gb >= 16 else None
        notes = "纯 CPU 环境，自动匹配 Light 轻量模型与离线 Marker 知识库"

    return HardwareProfile(
        os_name=os_name,
        arch=arch,
        device=device,
        device_name=device_name,
        vram_gb=vram_gb,
        system_ram_gb=ram_gb,
        cpu_count=cpu_count,
        supports_bf16=supports_bf16,
        recommended_tier=tier,
        recommended_batch_size=bs,
        recommended_ollama_model=ollama_rec,
        notes=notes,
    )


def amp_context(device: torch.device | str, enabled: bool = True):
    """Cross-platform safe autocast context. Never calls autocast('cuda') on MPS/CPU."""
    dev_type = device.type if isinstance(device, torch.device) else str(device).split(":")[0]
    if not enabled or dev_type != "cuda" or not torch.cuda.is_available():
        return nullcontext()
    dtype = torch.bfloat16 if torch.cuda.is_bf16_supported() else torch.float16
    return torch.amp.autocast(device_type="cuda", dtype=dtype)


def cleanup_gpu_memory() -> None:
    """Explicitly release Python references and CUDA/MPS caches."""
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
        torch.cuda.ipc_collect()
    if getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
        try:
            torch.mps.empty_cache()
        except Exception:
            pass
