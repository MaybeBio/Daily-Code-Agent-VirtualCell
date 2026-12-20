"""Pre-registration loader and tamper-evident reporting-integrity guard (PLAN-r3 §8.3, §13, §14).

Parses the constrained YAML subset in configs/preregistration.yaml and
configs/cytokine_symbol_map.yaml using pure Python 3.11 stdlib so no external PyYAML wheel
is required on disk-constrained hosts, and verifies the frozen SHA-256 checksum before
allowing any separation evaluation or report emission.
"""
from __future__ import annotations

import ast
from dataclasses import dataclass
import hashlib
import pathlib
import re

EXPECTED_PREREG_SHA256 = "4d90cafdac4eb98fb59d827de894d9897cfef388f60a6dc6318f87ff3c201064"
EXPECTED_CYTOKINE_MAP_SHA256 = "83117cc1d15db5394ba1c64e95df5647522ec55ade542e691b7246de0048c964"


class PreregistrationTamperError(RuntimeError):
    """Raised when frozen pre-registered panels or thresholds differ from the M0a lock."""


@dataclass(frozen=True)
class FrozenPreregistration:
    sha256_digest: str
    pinned_sha: str
    preserve_a_genes: tuple[str, ...]
    preserve_b_genes: tuple[str, ...]
    preserve_c_genes: tuple[str, ...]
    oppose_genes: tuple[str, ...]
    tau_fraction: float
    tau_min_lfc: float
    dec_choice_min_confidence: float
    dec_noul_min_confidence: float
    confound_banner: str
    oligo_rungs: tuple[dict[str, object], ...]


def default_repo_root() -> pathlib.Path:
    return pathlib.Path(__file__).resolve().parents[2]


def load_frozen_preregistration(
    repo_root: pathlib.Path | None = None,
    *,
    enforce_sha256: bool = True,
) -> FrozenPreregistration:
    root = repo_root or default_repo_root()
    path = root / "configs" / "preregistration.yaml"
    raw_bytes = path.read_bytes()
    digest = hashlib.sha256(raw_bytes).hexdigest()
    if enforce_sha256 and digest != EXPECTED_PREREG_SHA256:
        raise PreregistrationTamperError(
            f"preregistration.yaml SHA-256 mismatch: expected {EXPECTED_PREREG_SHA256}, got {digest}. "
            "Pre-registered panels, tau floor, and dec_* thresholds are frozen at M0a and cannot be tuned."
        )
    text = raw_bytes.decode("utf-8")

    def extract_panel(section_key: str) -> tuple[str, ...]:
        pattern = rf"{section_key}:[\s\S]*?genes:\s*(\[[^\]]+\])"
        m = re.search(pattern, text)
        if not m:
            raise PreregistrationTamperError(f"Missing panel {section_key} in preregistration.yaml")
        vals = ast.literal_eval(m.group(1))
        return tuple(str(v) for v in vals)

    def extract_float(key: str) -> float:
        m = re.search(rf"^\s*{key}:\s*([0-9.]+)\s*$", text, flags=re.MULTILINE)
        if not m:
            raise PreregistrationTamperError(f"Missing float {key} in preregistration.yaml")
        return float(m.group(1))

    def extract_str(key: str) -> str:
        m = re.search(rf'^\s*{key}:\s*"([^"]+)"', text, flags=re.MULTILINE)
        if not m:
            raise PreregistrationTamperError(f"Missing string {key} in preregistration.yaml")
        return m.group(1)

    rungs: list[dict[str, object]] = []
    rung_block_match = re.search(
        r"rungs:\n([\s\S]*?)\n  deacetylated_chitosan_oligomer_series:", text
    )
    if rung_block_match:
        current: dict[str, object] = {}
        for line in rung_block_match.group(1).splitlines():
            s = line.strip()
            if s.startswith("- rung:"):
                if current:
                    rungs.append(current)
                current = {"rung": int(s.split(":", 1)[1].strip())}
            elif ":" in s and not s.startswith("#"):
                k, v = s.split(":", 1)
                v_clean = v.strip()
                if v_clean.startswith('"') and v_clean.endswith('"'):
                    current[k.strip()] = v_clean[1:-1]
                elif v_clean in ("true", "false"):
                    current[k.strip()] = v_clean == "true"
                else:
                    try:
                        current[k.strip()] = int(v_clean) if "." not in v_clean else float(v_clean)
                    except ValueError:
                        current[k.strip()] = v_clean
        if current:
            rungs.append(current)

    return FrozenPreregistration(
        sha256_digest=digest,
        pinned_sha=extract_str("pinned_sha"),
        preserve_a_genes=extract_panel("preserve_a_cellular"),
        preserve_b_genes=extract_panel("preserve_b_humoral"),
        preserve_c_genes=extract_panel("preserve_c_apc"),
        oppose_genes=extract_panel("oppose_reactogenic"),
        tau_fraction=extract_float("tau_fraction"),
        tau_min_lfc=extract_float("tau_min_lfc"),
        dec_choice_min_confidence=extract_float("dec_choice_min_confidence"),
        dec_noul_min_confidence=extract_float("dec_noul_min_confidence"),
        confound_banner=extract_str("named_confound_banner"),
        oligo_rungs=tuple(rungs),
    )


def load_cytokine_symbol_map(
    repo_root: pathlib.Path | None = None,
    *,
    enforce_sha256: bool = True,
) -> dict[str, tuple[str, ...] | None]:
    root = repo_root or default_repo_root()
    path = root / "configs" / "cytokine_symbol_map.yaml"
    raw_bytes = path.read_bytes()
    digest = hashlib.sha256(raw_bytes).hexdigest()
    if enforce_sha256 and digest != EXPECTED_CYTOKINE_MAP_SHA256:
        raise PreregistrationTamperError(
            f"cytokine_symbol_map.yaml SHA-256 mismatch: expected {EXPECTED_CYTOKINE_MAP_SHA256}, got {digest}."
        )
    mapping: dict[str, tuple[str, ...] | None] = {}
    for line in raw_bytes.decode("utf-8").splitlines():
        m = re.match(r'^\s+"([^"]+)":\s+(.+)$', line)
        if not m:
            continue
        label, rhs = m.group(1), m.group(2).strip()
        if rhs == "null":
            mapping[label] = None
        else:
            parsed = ast.literal_eval(rhs)
            if isinstance(parsed, list):
                mapping[label] = tuple(str(x) for x in parsed)
            else:
                mapping[label] = (str(parsed),)
    return mapping
