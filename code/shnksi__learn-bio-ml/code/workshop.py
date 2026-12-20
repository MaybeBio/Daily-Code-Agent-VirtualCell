"""Launch the local workshop reader with the course's Python environment."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import math
import mimetypes
from pathlib import Path
import re
import struct
import subprocess
import sys
from threading import Lock
from urllib.parse import urlsplit, unquote
import webbrowser
import zlib

ROOT = Path(__file__).resolve().parent
CATALOG = json.loads((ROOT/"reader/workshops.json").read_text())
PORT = 8769
ARTIFACTS = {"metrics.json","frozen.pt","predictions.csv","final.json","restart.pt","phantoms.png","recipe.json"}
IDENTIFIER = re.compile(r"[a-f0-9]{32}\Z")
EXPRESSIONS = {"03":"bce_logits(z, y)", "06":"softmax(scores / sqrt(width)) @ v"}


def read(path):
    return json.loads(path.read_text())


def save(path, obj):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj,allow_nan=False))
    tmp.replace(path)


def recipe(request):
    unit = request.get("unit")
    if not isinstance(unit,str) or unit not in CATALOG:
        raise ValueError("Unknown workshop.")
    spec = CATALOG[unit]
    settings = request.get("settings")
    if not isinstance(settings,dict) or set(settings) != {key for key,_,_ in spec["controls"]}:
        raise ValueError("Choose a value for each build control.")
    for key, _, options in spec["controls"]:
        if type(settings[key]) is bool or settings[key] not in options:
            raise ValueError(f"Unknown choice for {key}.")
    device, seed, epochs = (request.get(k) for k in ("device","seed","epochs"))
    if device not in ("auto","mps","cpu") or type(seed) is not int or not 0 <= seed <= 999999:
        raise ValueError("Choose a supported device and an integer seed from 0 to 999999.")
    if epochs is not None and ("budget" not in spec or type(epochs) is not int or not 1 <= epochs <= 300):
        raise ValueError("Choose a training budget between 1 and 300.")
    expr = request.get("expression",EXPRESSIONS.get(unit,""))
    if not isinstance(expr,str) or len(expr)>220 or (unit not in EXPRESSIONS and expr):
        raise ValueError("Invalid model expression.")
    guess = request.get("prediction")
    if guess is not None and (type(guess) not in (float,int) or abs(guess)>1e10 or not math.isfinite(guess)):
        raise ValueError("Enter a finite numerical prediction or leave it empty.")
    return dict(unit=unit,settings=settings,expression=expr,device=device,seed=seed,epochs=epochs,prediction=guess)


def make_png(folder):
    """Encode the experiment's raw grayscale montage for browser display."""
    pgm = folder / "phantoms.pgm"
    magic, size, peak, pixels = pgm.read_bytes().split(b"\n",3)
    w,h = map(int,size.split())
    if magic!=b"P5" or peak!=b"255" or len(pixels)!=w*h:
        raise ValueError("Invalid montage.")
    def chunk(tag, data):
        return struct.pack(">I",len(data))+tag+data+struct.pack(">I",zlib.crc32(tag+data))
    rows = b"".join(b"\0"+pixels[i:i+w] for i in range(0,len(pixels),w))
    (folder/"phantoms.png").write_bytes(b"\x89PNG\r\n\x1a\n"+chunk(b"IHDR",struct.pack(">2I5B",w,h,8,0,0,0,0))
                                       +chunk(b"IDAT",zlib.compress(rows))+chunk(b"IEND",b""))


def timestamp():
    return datetime.now(timezone.utc).isoformat()


class Runs:
    def __init__(self, root):
        self.root = root
        root.mkdir(parents=True,exist_ok=True)
        self.lock = Lock()
        self.worker = ThreadPoolExecutor(max_workers=1)
        for path in root.glob("*/status.json"):
            state = read(path)
            if state["status"] in ("queued","running"):
                state.update(status="failed",error="The local workshop stopped during this job. Start a fresh run.")
                save(path,state)

    def folder(self, token):
        if not isinstance(token,str) or not IDENTIFIER.fullmatch(token):
            raise ValueError("Invalid run ID.")
        return self.root/token

    def submit(self, body):
        spec = recipe(body)
        folder = self.folder(body.get("id"))
        with self.lock:
            if folder.exists():
                if read(folder/"recipe.json") != spec:
                    raise ValueError("This run ID already belongs to another recipe.")
                return read(folder/"status.json")
            if sum(read(p)["status"] in ("queued","running") for p in self.root.glob("*/status.json")) >= 6:
                raise ValueError("Six local jobs are already queued. Wait for one to finish.")
            folder.mkdir()
            save(folder/"recipe.json",spec)
            state = dict(id=folder.name,unit=spec["unit"],status="queued",phase="train",created=timestamp())
            save(folder/"status.json",state)
            self.worker.submit(self.execute,folder,state.copy())
            return state

    def score(self, token):
        folder = self.folder(token)
        with self.lock:
            state = read(folder/"status.json")
            if state["unit"] != "16" or state["status"] != "ready":
                raise ValueError("Select a completed capstone run first.")
            if (folder/"final.json").exists():
                return state
            state.update(status="queued",phase="final")
            save(folder/"status.json",state)
            self.worker.submit(self.execute,folder,state.copy())
            return state

    def execute(self,folder,state):
        path = folder/"status.json"
        state.update(status="running",error=None)
        save(path,state)
        try:
            if state["phase"] == "train":
                argv = [sys.executable,__file__,"--worker",str(folder)]
            else:
                argv = [sys.executable,"course.py","final","--out",str(folder)]
            proc = subprocess.run(argv,cwd=ROOT,capture_output=True,text=True,timeout=360)
            if proc.returncode:
                raise ValueError((proc.stderr or proc.stdout).strip().splitlines()[-1][:550])
            state["status"] = "ready"
        except Exception as error:
            state.update(status="ready" if state["phase"]=="final" else "failed",error=str(error))
        save(path,state)

    def info(self, token):
        folder = self.folder(token)
        state = read(folder/"status.json")
        state["recipe"] = read(folder/"recipe.json")
        if state["status"]=="ready":
            state["record"] = read(folder/"metrics.json")
            state["artifacts"] = sorted(p.name for p in folder.iterdir() if p.name in ARTIFACTS)
            if (folder/"final.json").exists():
                state["final"] = read(folder/"final.json")
        return state

    def history(self,unit):
        if unit not in CATALOG:
            raise ValueError("Unknown workshop.")
        states = (read(p) for p in self.root.glob("*/status.json"))
        return sorted((s for s in states if s["unit"]==unit),key=lambda s:s["created"],reverse=True)[:30]


class Reader(BaseHTTPRequestHandler):
    def send_data(self, code, data, mime):
        self.send_response(code)
        self.send_header("Content-Type",mime)
        self.send_header("Content-Length",str(len(data)))
        self.send_header("Cache-Control","no-store")
        self.send_header("X-Content-Type-Options","nosniff")
        self.send_header("Referrer-Policy","no-referrer")
        self.end_headers()
        try:
            self.wfile.write(data)
        except (BrokenPipeError,ConnectionResetError):
            pass

    def send_json(self,obj,code=200):
        self.send_data(code,json.dumps(obj,allow_nan=False).encode(),"application/json")

    def local_host(self):
        return self.headers.get("Host") in {f"{h}:{self.server.server_port}" for h in ("127.0.0.1","localhost")}

    def do_GET(self):
        if not self.local_host():
            return self.send_json({"error":"Use the local reader address."},403)
        path = unquote(urlsplit(self.path).path).strip("/")
        try:
            if path=="api/status":
                return self.send_json({"app":"bio-ml-workshops","units":len(CATALOG)})
            if path.startswith("api/history/"):
                return self.send_json(self.server.runs.history(path.removeprefix("api/history/")))
            if path.startswith("api/job/"):
                return self.send_json(self.server.runs.info(path.removeprefix("api/job/")))
            if path.startswith("artifact/"):
                _,token,name = path.split("/")
                if name not in ARTIFACTS:
                    raise FileNotFoundError()
                file = self.server.runs.folder(token)/name
            elif path.startswith("biology/"):
                base = (ROOT.parent/"learn-genomics/reader-prototype/dist").resolve()
                file = (base/path.removeprefix("biology/")).resolve()
                if not file.is_relative_to(base):
                    raise FileNotFoundError()
            else:
                file = (ROOT/(path or "index.html")).resolve()
                if not (file.is_relative_to(ROOT) and (file == ROOT/"index.html" or
                        (file.parent in (ROOT/"reader",ROOT/"bioml",ROOT/"practice") and
                         file.suffix in (".js",".css",".py",".json")) or
                        (file.parent == ROOT/"figures" and
                         file.suffix in (".svg",".png",".jpg",".jpeg")) or
                        (file.is_relative_to(ROOT/"reader"/"katex") and
                         file.suffix in (".js",".css",".woff2",".woff",".ttf")))):
                    raise FileNotFoundError()
            if not file.is_file():
                raise FileNotFoundError()
            mime = mimetypes.guess_type(file.name)[0] or "application/octet-stream"
            if file.suffix==".py":
                mime="text/plain; charset=utf-8"
            self.send_data(200,file.read_bytes(),mime)
        except (ValueError,FileNotFoundError):
            self.send_json({"error":"Page or run could not be found."},404)

    def do_POST(self):
        origin = self.headers.get("Origin")
        if not self.local_host() or origin not in (None,"http://"+self.headers["Host"]) or self.headers.get("X-Workshop")!="local":
            return self.send_json({"error":"Open this workshop on its local address."},403)
        try:
            length = int(self.headers.get("Content-Length","0"))
            if self.headers.get_content_type()!="application/json" or not 0<length<=4096:
                raise ValueError("Invalid workshop request.")
            data = json.loads(self.rfile.read(length))
            if not isinstance(data,dict):
                raise ValueError("Invalid request.")
            if self.path=="/api/run":
                result = self.server.runs.submit(data)
            elif self.path=="/api/final":
                result = self.server.runs.score(data.get("id"))
            else:
                return self.send_json({"error":"Unknown action."},404)
            self.send_json(result,202)
        except (ValueError,TypeError,FileNotFoundError) as error:
            self.send_json({"error":str(error)},400)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--port",type=int,default=PORT)
    p.add_argument("--open",action="store_true")
    p.add_argument("--runs",type=Path,default=ROOT/"runs/reader")
    p.add_argument("--worker",type=Path,help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.worker:
        from bioml.workshop_models import train
        train(read(args.worker/"recipe.json"),args.worker)
        if (args.worker/"phantoms.pgm").exists():
            make_png(args.worker)
        return
    url=f"http://127.0.0.1:{args.port}/"
    try:
        server=ThreadingHTTPServer(("127.0.0.1",args.port),Reader)
    except OSError:
        from urllib.request import urlopen
        try:
            with urlopen(url+"api/status",timeout=1) as response:
                active=json.load(response).get("app")=="bio-ml-workshops"
        except (ValueError,OSError):
            active=False
        if not active:
            raise SystemExit("Workshop port unavailable. Choose --port followed by a free port.")
        if args.open:
            webbrowser.open(url)
        print("Workshop already running at",url)
        return
    url=f"http://127.0.0.1:{server.server_port}/"
    server.runs=Runs(args.runs)
    print("Local workshop reader:",url,flush=True)
    if args.open:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
        server.runs.worker.shutdown()


if __name__=="__main__":
    main()
