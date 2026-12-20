"""Train each of the 16 interactive workshop recipes through a disposable loopback reader and verify its evidence."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic, sleep
from urllib.request import Request, urlopen
from uuid import uuid4

ROOT = Path(__file__).resolve().parents[1]
CATALOG = json.loads((ROOT / "reader/workshops.json").read_text())


def request(url, path, data=None):
    req = Request(
        url + path,
        data=None if data is None else json.dumps(data).encode(),
        headers={"Content-Type": "application/json", "X-Workshop": "local", "Origin": url.rstrip("/")},
    )
    with urlopen(req, timeout=15) as response:
        return json.load(response)


def wait(url, token):
    end = monotonic() + 180
    while monotonic() < end:
        job = request(url, "api/job/" + token)
        if job["status"] not in ("queued", "running"):
            return job
        sleep(.15)
    raise TimeoutError(token)


def nested(value, path):
    for key in path.split("."):
        value = value[key]
    return value


def execute(url, unit, device, variant=False, expression=None):
    w = CATALOG[unit]
    spec = dict(
        id=uuid4().hex, unit=unit, device=device, seed=17, epochs=None, prediction=.5,
        settings={key: options[-1 if variant else 0] for key, _, options in w["controls"]},
    )
    if expression is not None:
        spec["expression"] = expression
    started = request(url, "api/run", spec)
    job = wait(url, started["id"])
    assert job["status"] == "ready", job
    assert request(url, "api/run", spec)["id"] == started["id"]
    assert job["recipe"]["settings"] == spec["settings"] and job["recipe"]["prediction"] == .5
    r = job["record"]["results"]
    for p in [w["metrics"][1], w["metrics"][3]]:
        assert isinstance(nested(r, p), (float, int)), p
    if w["extra"]:
        assert nested(r, w["extra"][1]) is not None
    assert job["artifacts"] and job["id"] in [j["id"] for j in request(url, "api/history/" + unit)]
    print(f"PASS {unit} {'variant' if variant else 'default'} · {job['record']['seconds']} s", flush=True)
    return job


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--device", choices=["cpu", "mps", "auto"], default="auto")
    args = p.parse_args()
    with TemporaryDirectory(prefix="ml-workshop-check-") as tmp:
        root = Path(tmp)
        with (root / "server.log").open("w") as log:
            proc = subprocess.Popen(
                [sys.executable, "workshop.py", "--port", "0", "--runs", str(root / "runs")],
                cwd=ROOT, stdout=subprocess.PIPE, stderr=log, text=True,
            )
            try:
                url = proc.stdout.readline().strip().split()[-1]
                assert request(url, "api/status")["units"] == 16
                for unit in CATALOG:
                    first = execute(url, unit, args.device)
                    second = execute(url, unit, args.device, True)
                    if unit == "03":
                        edited = execute(url, unit, args.device, expression="mean(square(sigmoid(z) - y))")
                        assert edited["record"]["results"]["epoch_bce"] != first["record"]["results"]["epoch_bce"]
                    if unit == "06":
                        edited = execute(url, unit, args.device, expression="softmax(scores) @ v")
                        assert edited["record"]["results"]["masked_dev_nats"] != first["record"]["results"]["masked_dev_nats"]
                    if unit == "09":
                        with urlopen(url + f"artifact/{second['id']}/phantoms.png") as response:
                            assert response.read(8) == b"\x89PNG\r\n\x1a\n"
                    if unit == "16":
                        assert "final" not in first and "final.json" not in first["artifacts"]
                        request(url, "api/final", {"id": first["id"]})
                        scored = wait(url, first["id"])
                        assert scored["final"]["calibrated"]["n"] == 10
                        assert scored["final"]["frozen_sha256"] == first["record"]["results"]["artifact_sha256"]
                        assert "predictions.csv" in scored["artifacts"]
                bad = dict(
                    id=uuid4().hex, unit="06", device=args.device, seed=17, epochs=1,
                    expression="softmax(scores)", settings={"width": 16, "mixing": "attention"},
                )
                request(url, "api/run", bad)
                assert wait(url, bad["id"])["status"] == "failed"
                print("PASS all 16 workshops, custom expressions, 2D montage artifact and separate Unit 16 capstone evaluation.")
            finally:
                proc.terminate()
                proc.wait(timeout=15)


if __name__ == "__main__":
    main()
