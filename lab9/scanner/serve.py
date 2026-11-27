"""Serve the Genome Gazette web app and expose the FASTA files stored in this repository.

    python serve.py            # then open http://127.0.0.1:8000

Routes
    /            the web app (index.html)
    /api/list    JSON list of FASTA files found in the repository
    /api/fasta   plain-text contents of one file: /api/fasta?path=<repo-relative path>
                 (.gz files are decompressed on the server)

Only files with a FASTA extension inside the repository root are served.
The server binds to 127.0.0.1 only.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, quote, urlparse

HERE = Path(__file__).resolve().parent          # .../lab9/scanner
REPO = HERE.parents[1]                          # .../bioinfo (repository root)

FASTA_EXT = (".fa", ".fasta", ".fna", ".fas", ".fa.gz", ".fasta.gz", ".fna.gz", ".fas.gz")
SKIP_DIRS = {".git", "node_modules", "__pycache__"}
MAX_BYTES = 300 * 1024 * 1024


def is_fasta(name: str) -> bool:
    return name.lower().endswith(FASTA_EXT)


def list_fasta() -> list[dict]:
    found = []
    for root, dirs, files in os.walk(REPO):
        dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
        for f in files:
            if not is_fasta(f):
                continue
            full = Path(root) / f
            rel = full.relative_to(REPO).as_posix()
            found.append({"path": rel, "size": full.stat().st_size})
    found.sort(key=lambda d: d["path"].lower())
    return found


def resolve_repo_file(rel: str) -> Path:
    """Map a repo-relative path to a real file, refusing anything outside the repo."""
    if not rel or rel.startswith("/") or ".." in Path(rel).parts:
        raise ValueError("invalid path")
    target = (REPO / rel).resolve()
    if REPO.resolve() not in target.parents:
        raise ValueError("path is outside the repository")
    if not target.is_file() or not is_fasta(target.name):
        raise FileNotFoundError("not a FASTA file in the repository")
    if target.stat().st_size > MAX_BYTES:
        raise ValueError("file is too large")
    return target


class Handler(SimpleHTTPRequestHandler):
    def do_GET(self):
        url = urlparse(self.path)
        if url.path == "/api/list":
            return self._json(list_fasta())
        if url.path == "/api/fasta":
            rel = parse_qs(url.query).get("path", [""])[0]
            try:
                target = resolve_repo_file(rel)
            except FileNotFoundError as e:
                return self._text(404, str(e))
            except ValueError as e:
                return self._text(400, str(e))
            data = target.read_bytes()
            if target.name.lower().endswith(".gz"):
                data = gzip.decompress(data)
            return self._text(200, data.decode("utf-8", errors="replace"))
        return super().do_GET()

    def _json(self, obj):
        body = json.dumps(obj).encode("utf-8")
        self.send_response(200)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _text(self, code, msg):
        body = msg.encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "text/plain; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, fmt, *args):  # keep the console quiet
        pass


def main() -> int:
    ap = argparse.ArgumentParser(description="Serve the Genome Gazette scanner web app.")
    ap.add_argument("--port", type=int, default=8000)
    args = ap.parse_args()
    handler = partial(Handler, directory=str(HERE))
    server = ThreadingHTTPServer(("127.0.0.1", args.port), handler)
    print(f"Genome Gazette running at http://127.0.0.1:{args.port}  (repository: {REPO})")
    print("Press Ctrl+C to stop.")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
