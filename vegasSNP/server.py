#!/usr/bin/env python3
"""VegasSNP local server: serves the web page and runs bowtie2/BWA + samtools + bcftools natively.

Usage: python3 server.py [--port 8001] [--threads N] [--workdir DIR] [--no-browser]
Binds to 127.0.0.1 only; input files never leave this machine.
"""
import argparse
import atexit
import json
import os
import re
import shutil
import signal
import sys
import tempfile
import threading
import uuid
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

import engine

HERE = os.path.dirname(os.path.abspath(__file__))
STATIC = {"/": "index.html", "/index.html": "index.html", "/app.js": "app.js", "/viewer.js": "viewer.js"}
MIME = {".html": "text/html; charset=utf-8", ".js": "application/javascript; charset=utf-8"}
KINDS = ("ref", "r1", "r2")
DOWNLOADS = {
    "bam": ("aln.bam", ".bam", "application/octet-stream"),
    "bai": ("aln.bam.bai", ".bam.bai", "application/octet-stream"),
    "vcf": ("variants.vcf", ".vcf", "text/plain"),
    "fasta": ("consensus.fasta", ".consensus.fasta", "text/plain"),
}

JOBS = {}
JOBS_LOCK = threading.Lock()
DEFAULT_PORT = 8001  # 8000 is used by the IGV report server
CONFIG = {"threads": os.cpu_count() or 1, "workdir": None, "port": DEFAULT_PORT}


def sample_name(r1_name):
    base = re.sub(r"(_R1)?(_001)?\.(fastq|fq)(\.gz)?$", "", r1_name or "sample", flags=re.I)
    return re.sub(r"[^A-Za-z0-9._-]", "_", base) or "sample"


class Handler(BaseHTTPRequestHandler):
    server_version = "VegasSNP"

    def log_message(self, fmt, *args):
        pass

    # --- helpers
    def _send(self, code, body=b"", ctype="application/json", headers=None):
        if isinstance(body, (dict, list)):
            body = json.dumps(body).encode()
        elif isinstance(body, str):
            body = body.encode()
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        for k, v in (headers or {}).items():
            self.send_header(k, v)
        self.end_headers()
        self.wfile.write(body)

    def _err(self, code, msg):
        self._send(code, {"error": msg})

    def _host_ok(self):
        # Reject DNS-rebinding and cross-site requests: only the page served by this server may call the API.
        allowed = {f"127.0.0.1:{CONFIG['port']}", f"localhost:{CONFIG['port']}"}
        if self.headers.get("Host") not in allowed:
            return False
        origin = self.headers.get("Origin")
        if origin and urlparse(origin).netloc not in allowed:
            return False
        return True

    def _job(self, job_id):
        with JOBS_LOCK:
            return JOBS.get(job_id)

    def _json_body(self):
        n = int(self.headers.get("Content-Length") or 0)
        if n > 1 << 20:
            raise ValueError("body prea mare")
        return json.loads(self.rfile.read(n) or b"{}")

    # --- routing
    def do_GET(self):
        if not self._host_ok():
            return self._err(403, "interzis")
        url = urlparse(self.path)
        if url.path in STATIC:
            fn = STATIC[url.path]
            with open(os.path.join(HERE, fn), "rb") as fh:
                return self._send(200, fh.read(), MIME[os.path.splitext(fn)[1]])
        if url.path == "/api/info":
            return self._send(200, {"tools": engine.tool_info(), "threads": CONFIG["threads"], "defaults": engine.DEFAULTS})
        m = re.fullmatch(r"/api/jobs/([0-9a-f]{32})/(status|region|file/(\w+))", url.path)
        if not m:
            return self._err(404, "negăsit")
        job = self._job(m.group(1))
        if not job:
            return self._err(404, "job necunoscut")
        q = {k: v[0] for k, v in parse_qs(url.query).items()}
        try:
            if m.group(2) == "status":
                return self._send(200, job.snapshot(int(q.get("since", 0))))
            if m.group(2) == "region":
                data = engine.region_data(
                    job, int(q["contig"]), int(q["start"]), int(q["end"]), q.get("mode", "bases"),
                    want_reads=q.get("reads", "1") == "1", bins=int(q.get("bins", 2000)),
                )
                return self._send(200, data)
            return self._download(job, m.group(3))
        except (KeyError, ValueError):
            return self._err(400, "parametri invalizi")
        except engine.PipelineError as e:
            return self._err(400, str(e))

    def _download(self, job, kind):
        if kind not in DOWNLOADS or job.state != "done":
            return self._err(404, "fișier indisponibil")
        fname, suffix, ctype = DOWNLOADS[kind]
        path = job.path(fname)
        if not os.path.exists(path):
            return self._err(404, "fișier indisponibil")
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(os.path.getsize(path)))
        self.send_header("Content-Disposition", f'attachment; filename="{sample_name(job.names.get("r1")) + suffix}"')
        self.end_headers()
        with open(path, "rb") as fh:
            shutil.copyfileobj(fh, self.wfile, 1 << 20)

    def do_POST(self):
        if not self._host_ok():
            return self._err(403, "interzis")
        path = urlparse(self.path).path
        try:
            if path == "/api/jobs":
                body = self._json_body()
                params = engine.clean_params(body.get("params"))
                job_id = uuid.uuid4().hex
                workdir = tempfile.mkdtemp(prefix="job_", dir=CONFIG["workdir"])
                names = {k: str(v) for k, v in (body.get("names") or {}).items() if k in KINDS}
                with JOBS_LOCK:
                    JOBS[job_id] = engine.Job(job_id, workdir, params, names)
                return self._send(200, {"id": job_id})
            m = re.fullmatch(r"/api/jobs/([0-9a-f]{32})/start", path)
            if m:
                job = self._job(m.group(1))
                if not job or job.state != "created":
                    return self._err(409, "job indisponibil")
                job.state = "running"
                threading.Thread(target=engine.run_pipeline, args=(job, CONFIG["threads"]), daemon=True).start()
                return self._send(200, {"ok": True})
        except (ValueError, engine.PipelineError) as e:
            return self._err(400, str(e))
        return self._err(404, "negăsit")

    def do_PUT(self):
        # Raw file body, streamed to disk in 1 MB chunks (no size limit, no memory use).
        if not self._host_ok():
            return self._err(403, "interzis")
        m = re.fullmatch(r"/api/jobs/([0-9a-f]{32})/upload/(ref|r1|r2)", urlparse(self.path).path)
        job = self._job(m.group(1)) if m else None
        if not job or job.state != "created":
            return self._err(404, "job indisponibil")
        remaining = int(self.headers.get("Content-Length") or 0)
        with open(job.path(m.group(2) + ".upload"), "wb") as fh:
            while remaining > 0:
                chunk = self.rfile.read(min(1 << 20, remaining))
                if not chunk:
                    return self._err(400, "încărcare întreruptă")
                fh.write(chunk)
                remaining -= len(chunk)
        return self._send(200, {"ok": True})


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--port", type=int, default=DEFAULT_PORT)
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--workdir", default=None, help="folder pentru fișierele temporare (implicit: temp-ul sistemului)")
    ap.add_argument("--no-browser", action="store_true")
    args = ap.parse_args()
    CONFIG.update(threads=args.threads, port=args.port)
    if args.workdir:
        os.makedirs(args.workdir, exist_ok=True)
    try:
        server = ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
    except OSError as e:
        sys.exit(f"Nu pot porni pe portul {args.port}: {e}. Alege alt port cu --port.")
    CONFIG["workdir"] = tempfile.mkdtemp(prefix="vegassnp_", dir=args.workdir)
    atexit.register(shutil.rmtree, CONFIG["workdir"], ignore_errors=True)
    # `kill` (SIGTERM) must also run the cleanup above, not only Ctrl+C
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))

    url = f"http://localhost:{args.port}/"
    tools = engine.tool_info()
    print("VegasSNP:", url, flush=True)
    print("Programe:", ", ".join(f"{k} {v}" if v else f"{k} (lipsește)" for k, v in tools.items()), flush=True)
    print("Fișiere temporare:", CONFIG["workdir"], "(șterse la oprire)", flush=True)
    if not args.no_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
