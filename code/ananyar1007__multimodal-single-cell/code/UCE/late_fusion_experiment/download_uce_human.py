from pathlib import Path
import time
import botocore.session
from botocore import UNSIGNED
from botocore.config import Config
from botocore.exceptions import BotoCoreError, ClientError

BASE = Path.home() / "orcd/pool/optimuskg/data/uce_pretraining_human"
MANIFEST = BASE / "manifests/matched_sizes.tsv"
OUTPUT = BASE / "cellxgene"

BUCKET = "cellxgene-census-public-us-west-2"
PREFIX = "cell-census/2023-07-25/h5ads"

OUTPUT.mkdir(parents=True, exist_ok=True)

s3 = botocore.session.get_session().create_client(
    "s3",
    region_name="us-west-2",
    config=Config(
        signature_version=UNSIGNED,
        connect_timeout=15,
        read_timeout=120,
        retries={"max_attempts": 5},
        max_pool_connections=4,
    ),
)

datasets = []

with open(MANIFEST) as f:
    for line in f:
        dataset_id, size = line.strip().split("\t")
        datasets.append((dataset_id, int(size)))

print(f"Datasets to download: {len(datasets)}", flush=True)

for i, (dataset_id, expected_size) in enumerate(datasets, 1):
    destination = OUTPUT / f"{dataset_id}.h5ad"
    temporary = OUTPUT / f"{dataset_id}.h5ad.part"

    if destination.exists() and destination.stat().st_size == expected_size:
        print(f"[{i}/{len(datasets)}] SKIP {dataset_id}", flush=True)
        continue

    key = f"{PREFIX}/{dataset_id}.h5ad"

    for attempt in range(1, 6):
        try:
            current_size = temporary.stat().st_size if temporary.exists() else 0

            if current_size > expected_size:
                temporary.unlink()
                current_size = 0

            if current_size == expected_size:
                temporary.rename(destination)
                break

            print(
                f"[{i}/{len(datasets)}] {dataset_id} "
                f"({expected_size / 1e9:.2f} GB), "
                f"attempt {attempt}, "
                f"resuming at {current_size / 1e9:.2f} GB",
                flush=True,
            )

            response = s3.get_object(
                Bucket=BUCKET,
                Key=key,
                Range=f"bytes={current_size}-",
            )

            with open(temporary, "ab") as out:
                for chunk in response["Body"].iter_chunks(chunk_size=8 * 1024 * 1024):
                    if chunk:
                        out.write(chunk)

            if temporary.stat().st_size != expected_size:
                raise IOError("Downloaded file size does not match expected size")

            temporary.rename(destination)
            print("  COMPLETE", flush=True)
            break

        except (BotoCoreError, ClientError, OSError, IOError) as e:
            print(f"  ERROR: {e}", flush=True)
            if attempt < 5:
                time.sleep(10 * attempt)
            else:
                print(f"  FAILED: {dataset_id}", flush=True)

print("Download pass finished.", flush=True)
