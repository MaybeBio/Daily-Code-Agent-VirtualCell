"""Start the web interface:  python webapp/run.py  →  http://127.0.0.1:8000"""

import argparse
import sys
import webbrowser
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import uvicorn  # noqa: E402

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8000)
    parser.add_argument("--no-browser", action="store_true")
    args = parser.parse_args()
    url = f"http://{args.host}:{args.port}"
    print(f"Arayüz: {url}")
    if not args.no_browser:
        webbrowser.open(url)
    uvicorn.run("backend.server:app", host=args.host, port=args.port, log_level="warning")
