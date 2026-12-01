#!/usr/bin/env python3
"""Dev server: no caching + auto-reload the page whenever a file in this folder changes.
Usage: python3 serve.py [port]   (default 8791)"""
import os, sys, http.server, socketserver

ROOT = os.path.dirname(os.path.abspath(__file__))
SKIP = {'.git', 'node_modules', '__pycache__'}

def newest():
    m = 0
    for d, dirs, files in os.walk(ROOT):
        dirs[:] = [x for x in dirs if x not in SKIP]
        for f in files:
            try: m = max(m, os.stat(os.path.join(d, f)).st_mtime_ns)
            except OSError: pass
    return m

SNIP = b"""<script>(function(){var v=null;setInterval(function(){fetch('/__mtime',{cache:'no-store'}).then(function(r){return r.text()}).then(function(t){if(v===null)v=t;else if(t!==v)location.reload()}).catch(function(){})},700)})()</script>"""

class H(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *a, **k): super().__init__(*a, directory=ROOT, **k)
    def end_headers(self):
        self.send_header('Cache-Control', 'no-store, must-revalidate'); super().end_headers()
    def do_GET(self):
        p = self.path.split('?')[0]
        if p == '/__mtime':
            b = str(newest()).encode(); self.send_response(200); self.send_header('Content-Type', 'text/plain'); self.send_header('Content-Length', str(len(b))); self.end_headers(); self.wfile.write(b); return
        if p in ('/', '/index.html'):
            b = open(os.path.join(ROOT, 'index.html'), 'rb').read().replace(b'</body>', SNIP + b'</body>')
            self.send_response(200); self.send_header('Content-Type', 'text/html; charset=utf-8'); self.send_header('Content-Length', str(len(b))); self.end_headers(); self.wfile.write(b); return
        super().do_GET()
    def log_message(self, *a): pass

class S(socketserver.ThreadingTCPServer): allow_reuse_address = True; daemon_threads = True; request_queue_size = 256

if __name__ == '__main__':
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8791
    with S(('', port), H) as s: print('http://localhost:%d  (auto-reload on)' % port, flush=True); s.serve_forever()
