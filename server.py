"""
Simple HTTP server for serving the TerraFusion frontend.
Run:  python server.py
Serves index.html at http://localhost:{port from config.json}
"""

import http.server
import json
import os
import sys

_CFG_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "config.json")
if os.path.isfile(_CFG_PATH):
    with open(_CFG_PATH, "r", encoding="utf-8") as _f:
        _cfg = json.load(_f)
    PORT = _cfg.get("frontend", {}).get("port", 8080)
else:
    PORT = 8080

DIRECTORY = os.path.dirname(os.path.abspath(__file__))


class Handler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=DIRECTORY, **kwargs)


if __name__ == "__main__":
    with http.server.HTTPServer(("", PORT), Handler) as httpd:
        print(f"Serving TerraFusion frontend at http://localhost:{PORT}/index.html")
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            print("\nShutting down.")
            sys.exit(0)
