"""Pure-stdlib RFC 8032 Ed25519 signing + RFC 6962 SHA-256 Merkle sealing for CellSeam.

Direct port of SeamForge / BoundaryCore cryptographic provenance with zero external
crypto dependencies and offline tamper-evident verification.
"""

from __future__ import annotations

import hashlib
import json
import os
from collections.abc import Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

_P = (1 << 255) - 19
_L = (1 << 252) + 27742317777372353535851937790883648493
_D = (-121665 * pow(121666, _P - 2, _P)) % _P
_I = pow(2, (_P - 1) // 4, _P)


def _recover_x(y: int, sign: int) -> int:
    if y >= _P:
        raise ValueError("Non-canonical y coordinate (>= p)")
    y2 = (y * y) % _P
    u = (y2 - 1) % _P
    v = (_D * y2 + 1) % _P
    v3 = pow(v, 3, _P)
    v7 = (v3 * v3 * v) % _P
    x = (u * v3 * pow((u * v7) % _P, (_P - 5) // 8, _P)) % _P
    vx2 = (v * x * x) % _P
    if vx2 == u:
        pass
    elif vx2 == (-u) % _P:
        x = (x * _I) % _P
    else:
        raise ValueError("Point does not lie on Ed25519 curve")
    if x == 0 and sign == 1:
        raise ValueError("Non-canonical zero x with sign bit 1")
    if (x & 1) != sign:
        x = (_P - x) % _P
    return x


_BY = (4 * pow(5, _P - 2, _P)) % _P
_BX = _recover_x(_BY, 0)
_BASE_POINT = (_BX, _BY, 1, (_BX * _BY) % _P)
_IDENTITY = (0, 1, 1, 0)

Point = tuple[int, int, int, int]


def _point_add(p1: Point, p2: Point) -> Point:
    x1, y1, z1, t1 = p1
    x2, y2, z2, t2 = p2
    a = ((y1 - x1) * (y2 - x2)) % _P
    b = ((y1 + x1) * (y2 + x2)) % _P
    c = (t1 * 2 * _D * t2) % _P
    d = (z1 * 2 * z2) % _P
    e = (b - a) % _P
    f = (d - c) % _P
    g = (d + c) % _P
    h = (b + a) % _P
    return ((e * f) % _P, (g * h) % _P, (f * g) % _P, (e * h) % _P)


def _point_mul(scalar: int, point: Point) -> Point:
    acc = _IDENTITY
    addend = point
    s = scalar
    while s > 0:
        if s & 1:
            acc = _point_add(acc, addend)
        addend = _point_add(addend, addend)
        s >>= 1
    return acc


def _point_equal(p1: Point, p2: Point) -> bool:
    x1, y1, z1, _ = p1
    x2, y2, z2, _ = p2
    return ((x1 * z2 - x2 * z1) % _P == 0) and ((y1 * z2 - y2 * z1) % _P == 0)


def _point_compress(point: Point) -> bytes:
    x, y, z, _ = point
    zinv = pow(z, _P - 2, _P)
    ax = (x * zinv) % _P
    ay = (y * zinv) % _P
    return (ay | ((ax & 1) << 255)).to_bytes(32, "little")


def _point_decompress(data: bytes) -> Point:
    if len(data) != 32:
        raise ValueError(f"Expected 32-byte compressed point, got {len(data)}")
    raw = int.from_bytes(data, "little")
    y = raw & ((1 << 255) - 1)
    sign = (raw >> 255) & 1
    x = _recover_x(y, sign)
    return (x, y, 1, (x * y) % _P)


def _expand_secret(private_seed: bytes) -> tuple[int, bytes]:
    if len(private_seed) != 32:
        raise ValueError(f"Ed25519 seed must be 32 bytes, got {len(private_seed)}")
    digest = hashlib.sha512(private_seed).digest()
    a = int.from_bytes(digest[:32], "little")
    a &= (1 << 254) - 8
    a |= 1 << 254
    return a, digest[32:]


def ed25519_public_key(private_seed: bytes) -> bytes:
    a, _ = _expand_secret(private_seed)
    return _point_compress(_point_mul(a, _BASE_POINT))


def ed25519_sign(private_seed: bytes, message: bytes) -> bytes:
    a, prefix = _expand_secret(private_seed)
    pub = _point_compress(_point_mul(a, _BASE_POINT))
    r = int.from_bytes(hashlib.sha512(prefix + message).digest(), "little") % _L
    r_bytes = _point_compress(_point_mul(r, _BASE_POINT))
    k = int.from_bytes(hashlib.sha512(r_bytes + pub + message).digest(), "little") % _L
    s = (r + k * a) % _L
    return r_bytes + s.to_bytes(32, "little")


def ed25519_verify(public_key: bytes, message: bytes, signature: bytes) -> bool:
    if len(public_key) != 32 or len(signature) != 64:
        return False
    try:
        a_pt = _point_decompress(public_key)
        r_bytes = signature[:32]
        r_pt = _point_decompress(r_bytes)
    except ValueError:
        return False
    s = int.from_bytes(signature[32:], "little")
    if s >= _L:
        return False
    k = int.from_bytes(hashlib.sha512(r_bytes + public_key + message).digest(), "little") % _L
    lhs = _point_mul(8, _point_mul(s, _BASE_POINT))
    rhs = _point_mul(8, _point_add(r_pt, _point_mul(k, a_pt)))
    return _point_equal(lhs, rhs)


@dataclass(frozen=True)
class Ed25519KeyPair:
    private_seed: bytes
    public_key: bytes
    key_id: str = "cellseam-ed25519-v1"

    @classmethod
    def generate(
        cls, seed: bytes | str | None = None, key_id: str = "cellseam-ed25519-v1"
    ) -> Ed25519KeyPair:
        if seed is None:
            raw_seed = os.urandom(32)
        elif isinstance(seed, str):
            raw_seed = hashlib.sha256(seed.encode("utf-8")).digest()
        else:
            raw_seed = seed if len(seed) == 32 else hashlib.sha256(seed).digest()
        return cls(private_seed=raw_seed, public_key=ed25519_public_key(raw_seed), key_id=key_id)

    @property
    def public_hex(self) -> str:
        return self.public_key.hex()

    def sign(self, message: bytes) -> bytes:
        return ed25519_sign(self.private_seed, message)

    def verify(self, message: bytes, signature: bytes) -> bool:
        return ed25519_verify(self.public_key, message, signature)


def sha256_hex(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def merkle_leaf_hash(data: bytes) -> bytes:
    return hashlib.sha256(b"\x00" + data).digest()


def merkle_node_hash(left: bytes, right: bytes) -> bytes:
    return hashlib.sha256(b"\x01" + left + right).digest()


def _largest_pow2_lt(n: int) -> int:
    if n <= 1:
        return 0
    return 1 << ((n - 1).bit_length() - 1)


def compute_merkle_root(leaves: Sequence[bytes]) -> bytes:
    n = len(leaves)
    if n == 0:
        return hashlib.sha256(b"").digest()
    if n == 1:
        return merkle_leaf_hash(leaves[0])
    k = _largest_pow2_lt(n)
    return merkle_node_hash(compute_merkle_root(leaves[:k]), compute_merkle_root(leaves[k:]))


_DOMAIN_SEP = b"CELLSEAM-RECEIPT-V1\n"


def canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(
        obj,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
        allow_nan=False,
    ).encode("utf-8")


def _derive_leaves(payload: Any) -> list[bytes]:
    if isinstance(payload, dict):
        return [canonical_json_bytes({"k": k, "v": payload[k]}) for k in sorted(payload.keys())]
    if isinstance(payload, list):
        return [canonical_json_bytes(x) for x in payload]
    return [canonical_json_bytes(payload)]


def _preimage(receipt: dict[str, Any]) -> bytes:
    unsigned = {k: v for k, v in receipt.items() if k != "signature_hex"}
    return _DOMAIN_SEP + canonical_json_bytes(unsigned)


@dataclass
class VerificationReport:
    valid: bool
    errors: list[str] = field(default_factory=list)
    artifact_type: str = ""
    public_key_hex: str = ""
    payload_sha256: str = ""
    merkle_root_hex: str = ""
    leaf_count: int = 0

    def to_dict(self) -> dict[str, Any]:
        return {
            "valid": self.valid,
            "errors": list(self.errors),
            "artifact_type": self.artifact_type,
            "public_key_hex": self.public_key_hex,
            "payload_sha256": self.payload_sha256,
            "merkle_root_hex": self.merkle_root_hex,
            "leaf_count": self.leaf_count,
        }


DEFAULT_KEY_SEED = "metaventions-cellseam-v0.1.0-deterministic-arena-key"


def seal_file(
    payload: dict[str, Any],
    output_path: str | Path,
    *,
    artifact_type: str = "cellseam_benchmark",
    key_pair: Ed25519KeyPair | None = None,
) -> dict[str, Any]:
    kp = key_pair or Ed25519KeyPair.generate(seed=DEFAULT_KEY_SEED)
    payload_hash = sha256_hex(canonical_json_bytes(payload))
    leaves = _derive_leaves(payload)
    merkle_root = compute_merkle_root(leaves).hex()
    ts = datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")

    receipt: dict[str, Any] = {
        "schema_version": "cellseam.receipt.v1",
        "artifact_type": artifact_type,
        "rfc8032_scheme": "Ed25519",
        "rfc6962_hash": "SHA-256",
        "pqc_reserved_alg": "ML-DSA-65",
        "pqc_sig": None,
        "key_id": kp.key_id,
        "public_key_hex": kp.public_hex,
        "timestamp_utc": ts,
        "payload_sha256": payload_hash,
        "merkle_root_hex": merkle_root,
        "leaf_count": len(leaves),
        "scope_and_non_leakage": {
            "proves_byte_commitment_only": True,
            "proves_no_data_exfiltration": False,
            "zero_test_leakage_protocol": True,
        },
    }
    receipt["signature_hex"] = kp.sign(_preimage(receipt)).hex()
    doc = {"payload": payload, "receipt": receipt}

    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps(doc, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return doc


def verify_file(
    path: str | Path,
    *,
    expected_public_key_hex: str | None = None,
) -> VerificationReport:
    p = Path(path)
    if not p.exists():
        return VerificationReport(valid=False, errors=[f"File not found: {p}"])
    try:
        doc = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError, UnicodeDecodeError) as exc:
        return VerificationReport(valid=False, errors=[f"JSON parse error: {exc}"])

    errors: list[str] = []
    if not isinstance(doc, dict) or "payload" not in doc or "receipt" not in doc:
        return VerificationReport(valid=False, errors=["Missing payload/receipt keys"])
    payload = doc["payload"]
    receipt = doc["receipt"]
    if receipt.get("pqc_sig") is not None:
        errors.append("Unverifiable non-null pqc_sig (fail-closed)")

    actual_payload_hash = sha256_hex(canonical_json_bytes(payload))
    if actual_payload_hash != receipt.get("payload_sha256"):
        errors.append("Payload SHA-256 mismatch")

    leaves = _derive_leaves(payload)
    actual_root = compute_merkle_root(leaves).hex()
    if len(leaves) != receipt.get("leaf_count"):
        errors.append("Leaf count mismatch")
    if actual_root != receipt.get("merkle_root_hex"):
        errors.append("Merkle root mismatch")

    pub_hex = str(receipt.get("public_key_hex", ""))
    if expected_public_key_hex is not None and pub_hex != expected_public_key_hex:
        errors.append("Public key mismatch")
    try:
        sig_ok = ed25519_verify(
            bytes.fromhex(pub_hex), _preimage(receipt), bytes.fromhex(receipt["signature_hex"])
        )
    except (ValueError, KeyError, TypeError) as exc:
        sig_ok = False
        errors.append(f"Ed25519 error: {exc}")
    if not sig_ok:
        errors.append("Ed25519 signature invalid")

    return VerificationReport(
        valid=len(errors) == 0,
        errors=errors,
        artifact_type=str(receipt.get("artifact_type", "")),
        public_key_hex=pub_hex,
        payload_sha256=actual_payload_hash,
        merkle_root_hex=actual_root,
        leaf_count=len(leaves),
    )
