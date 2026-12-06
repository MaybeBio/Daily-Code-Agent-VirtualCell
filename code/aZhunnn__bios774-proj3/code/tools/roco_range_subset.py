"""Fetch a reproducible small ROCOv2 subset from official ZIP members via HTTP ranges."""
from __future__ import annotations

import argparse
import csv
import io
import random
import struct
import urllib.request
import zlib
from pathlib import Path


def get(url: str, start: int, end: int) -> bytes:
    request = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end}"})
    with urllib.request.urlopen(request, timeout=120) as response:
        data = response.read()
    if len(data) != end - start + 1:
        raise RuntimeError(f"Range mismatch for {url}: expected {end-start+1}, got {len(data)}")
    return data


def central_directory(url: str, size: int) -> dict[str, tuple[int, int, int, int, int]]:
    tail_start = max(0, size - 8_000_000)
    tail = get(url, tail_start, size - 1)
    eocd = tail.rfind(b"PK\x05\x06")
    if eocd < 0:
        raise RuntimeError("ZIP end-of-central-directory record not found")
    _, _, _, _, count, cd_size, cd_offset, comment_len = struct.unpack_from("<4s4H2IH", tail, eocd)
    if cd_offset >= tail_start:
        directory = tail[cd_offset - tail_start:cd_offset - tail_start + cd_size]
    else:
        directory = get(url, cd_offset, cd_offset + cd_size - 1)
    result = {}
    pos = 0
    for _ in range(count):
        if directory[pos:pos + 4] != b"PK\x01\x02":
            raise RuntimeError("Unexpected ZIP central-directory signature")
        fields = struct.unpack_from("<4s6H3I5H2I", directory, pos)
        compressed, uncompressed = fields[8], fields[9]
        name_len, extra_len, comment_len = fields[10], fields[11], fields[12]
        local_offset = fields[16]
        name = directory[pos + 46:pos + 46 + name_len].decode("utf-8")
        result[Path(name).name] = (local_offset, compressed, uncompressed, fields[4], fields[7])
        pos += 46 + name_len + extra_len + comment_len
    return result


def fetch_member(url: str, entry: tuple[int, int, int, int, int]) -> bytes:
    local_offset, compressed, _, method, _ = entry
    header = get(url, local_offset, local_offset + 30 - 1)
    name_len, extra_len = struct.unpack_from("<HH", header, 26)
    payload = get(url, local_offset + 30 + name_len + extra_len, local_offset + 30 + name_len + extra_len + compressed - 1)
    if method == 0:
        return payload
    if method == 8:
        return zlib.decompress(payload, -15)
    raise RuntimeError(f"Unsupported ZIP compression method {method}")


def read_captions(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows or "ID" not in rows[0] or "Caption" not in rows[0]:
        raise ValueError(f"Unexpected ROCO caption schema in {path}")
    return [{"ID": row["ID"], "Caption": row["Caption"]} for row in rows if row["ID"] and row["Caption"]]


def build_split(root: Path, split: str, rows: list[dict[str, str]], entries: dict[str, tuple[int, int, int, int, int]], url: str, count: int, seed: int) -> None:
    available = [row for row in rows if row["ID"] + ".jpg" in entries or row["ID"] + ".png" in entries or row["ID"] in entries]
    selected = sorted(random.Random(seed).sample(available, min(count, len(available))), key=lambda row: row["ID"])
    image_dir = root / f"{split}_images"
    image_dir.mkdir(parents=True, exist_ok=True)
    output_rows = []
    for row in selected:
        name = next((candidate for candidate in (row["ID"], row["ID"] + ".jpg", row["ID"] + ".png") if candidate in entries), None)
        if name is None:
            continue
        suffix = Path(name).suffix or ".jpg"
        destination = image_dir / f"{row['ID']}{suffix}"
        if not destination.exists():
            destination.write_bytes(fetch_member(url, entries[name]))
        output_rows.append({"ID": row["ID"] + suffix, "Caption": row["Caption"]})
    with (root / f"{split}_captions.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["ID", "Caption"])
        writer.writeheader()
        writer.writerows(output_rows)
    print(split, len(output_rows), "of", len(rows), "caption rows; pairing retained")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--valid-url", required=True)
    parser.add_argument("--test-url", required=True)
    parser.add_argument("--valid-captions", type=Path, required=True)
    parser.add_argument("--test-captions", type=Path, required=True)
    parser.add_argument("--valid-size", type=int, required=True)
    parser.add_argument("--test-size", type=int, required=True)
    parser.add_argument("--train-count", type=int, default=160)
    parser.add_argument("--valid-count", type=int, default=40)
    parser.add_argument("--test-count", type=int, default=100)
    parser.add_argument("--seed", type=int, default=2026)
    args = parser.parse_args()
    args.root.mkdir(parents=True, exist_ok=True)
    valid_entries = central_directory(args.valid_url, args.valid_size)
    test_entries = central_directory(args.test_url, args.test_size)
    valid_rows = read_captions(args.valid_captions)
    test_rows = read_captions(args.test_captions)
    random.Random(args.seed).shuffle(valid_rows)
    validation_rows = valid_rows[:args.valid_count]
    training_rows = valid_rows[args.valid_count:]
    build_split(args.root, "train", training_rows, valid_entries, args.valid_url, args.train_count, args.seed)
    build_split(args.root, "valid", validation_rows, valid_entries, args.valid_url, args.valid_count, args.seed + 1)
    build_split(args.root, "test", test_rows, test_entries, args.test_url, args.test_count, args.seed + 2)


if __name__ == "__main__":
    main()
