#!/usr/bin/env python3
"""Local server for the trajectory viewer: serves the page and packs any run folder on demand.

usage: python3 tools/viewer/serve.py [port]        (default 8000; then open http://localhost:8000)

  GET /api/runs                       run folders under runs/ and examples/ that have dcd/traj_*.dcd
  GET /api/data?run=<rel>&frames=<n>  viewer data for that folder (packed by make_data.pack)
  GET /api/data?dir=<abs path>        same, for a folder given by absolute path

Listens on 127.0.0.1 only. Packed data is cached until the folder's trajectories change.
"""
import json
import os
import sys
import threading
import time
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import make_data  # noqa: E402

ROOTS = ("runs", "examples")
_cache, _lock = {}, threading.Lock()


def find_runs():
    out = []
    for root in ROOTS:
        base = os.path.join(REPO, root)
        if not os.path.isdir(base):
            continue
        for name in sorted(os.listdir(base)):
            path = os.path.join(base, name)
            reps = make_data.replicas(path)
            if not reps:
                continue
            dcd = os.path.join(path, "dcd", f"traj_{reps[0]}.dcd")
            log = make_data._read(os.path.join(path, "run.log"))
            out.append({
                "id": f"{root}/{name}", "name": name, "root": root, "replicas": len(reps),
                "modified": os.path.getmtime(dcd), "sizeMB": round(os.path.getsize(dcd) * len(reps) / 1e6, 1),
                "finished": "Finished " in log,
                "running": time.time() - os.path.getmtime(dcd) < 180,  # wrote a frame recently
            })
    out.sort(key=lambda r: -r["modified"])
    return out


def resolve(query):
    """Absolute run folder from ?run=<runs|examples>/<name> or ?dir=<absolute path>."""
    if "dir" in query:
        path = os.path.realpath(os.path.expanduser(query["dir"][0]))
    else:
        rel = query.get("run", [""])[0]
        path = os.path.realpath(os.path.join(REPO, rel))
        if not any(path.startswith(os.path.join(REPO, r) + os.sep) for r in ROOTS):
            raise ValueError("run must be a folder under runs/ or examples/")
    if not os.path.isdir(path):
        raise ValueError(f"no such folder: {path}")
    return path


def packed(path, frames):
    reps = make_data.replicas(path)
    stamp = tuple(os.path.getmtime(os.path.join(path, "dcd", f"traj_{k}.dcd")) for k in reps)
    key = (path, frames)
    with _lock:
        hit = _cache.get(key)
        if hit and hit[0] == stamp:
            return hit[1]
    body = json.dumps(make_data.pack(path, None, frames), separators=(",", ":")).encode()
    with _lock:
        _cache.clear()  # keep one packed run in memory
        _cache[key] = (stamp, body)
    return body


class Handler(SimpleHTTPRequestHandler):
    def __init__(self, *a, **kw):
        super().__init__(*a, directory=HERE, **kw)

    def log_message(self, fmt, *args):
        if "/api/" in (args[0] if args else ""):
            super().log_message(fmt, *args)

    def send_json(self, code, body):
        if not isinstance(body, bytes):
            body = json.dumps(body).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        url = urlparse(self.path)
        q = parse_qs(url.query)
        if url.path == "/api/runs":
            return self.send_json(200, {"runs": find_runs()})
        if url.path == "/api/data":
            try:
                frames = max(10, min(2000, int(q.get("frames", ["300"])[0])))
                return self.send_json(200, packed(resolve(q), frames))
            except Exception as e:  # report the reason to the page
                return self.send_json(400, {"error": str(e)})
        return super().do_GET()


def main():
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8000
    server = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    print(f"Viewer on http://localhost:{port}  (runs from {REPO}/runs and examples)")
    server.serve_forever()


if __name__ == "__main__":
    main()
