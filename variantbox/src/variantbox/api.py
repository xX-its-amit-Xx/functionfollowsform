"""Authenticated HTTP transport. No evaluator, raw-data, or run-listing route."""
from __future__ import annotations

import hmac
import json
import secrets
import urllib.error
import urllib.request
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from pydantic import ValidationError

from .lab import LabError, LandscapeLab

ROUTES = {
    "budget": lambda lab, rid, b: lab.budget(rid),
    "observations": lambda lab, rid, b: lab.observations(rid),
    "notebook": lambda lab, rid, b: lab.notebook(rid),
    "append_note": lambda lab, rid, b: lab.append_note(rid, b["entry"]),
    "purchase": lambda lab, rid, b: lab.purchase(rid, b["variant_id"], b.get("pre_entry_id")),
    "submit": lambda lab, rid, b: lab.submit(rid, b["predictions"], b.get("kind", "checkpoint")),
}


def admin_secret(private: Path):
    path = private / "server_admin_token"
    if not path.exists():
        # O_EXCL prevents concurrent servers from replacing the secret.
        import os
        try:
            fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        except FileExistsError:
            pass
        else:
            with os.fdopen(fd, "w") as stream:
                stream.write(secrets.token_urlsafe(32))
    return path.read_text().strip()


def http_server(lab: LandscapeLab, host="127.0.0.1", port=8766, admin_token=None):
    admin = admin_token or admin_secret(lab.private)

    class Handler(BaseHTTPRequestHandler):
        def do_POST(self):
            try:
                length = int(self.headers.get("Content-Length", "0"))
                if not 0 < length <= 8_000_000:
                    raise LabError("invalid request size")
                body = json.loads(self.rfile.read(length))
                if not isinstance(body, dict):
                    raise LabError("request must be an object")
                token = self.headers.get("Authorization", "").removeprefix("Bearer ")
                route = self.path.strip("/")
                if route == "create_run":
                    if not hmac.compare_digest(token, admin):
                        raise PermissionError()
                    result = lab.create_run(body.get("policy", "external"), body.get("seed", 0))
                elif route in ROUTES:
                    rid = body["run_id"]
                    lab.authenticate(rid, token)
                    result = ROUTES[route](lab, rid, body)
                else:
                    self._send(404, {"error": "unknown route"})
                    return
                self._send(200, result)
            except PermissionError:
                self._send(403, {"error": "invalid credentials"})
            except LabError as exc:
                self._send(409, {"error": str(exc)})
            except (KeyError, TypeError, ValueError, ValidationError):
                self._send(400, {"error": "invalid request"})
            except Exception:
                self._send(500, {"error": "internal error"})

        def _send(self, status, value):
            raw = json.dumps(value, allow_nan=False).encode()
            self.send_response(status)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(raw)))
            self.end_headers()
            self.wfile.write(raw)

        def log_message(self, *args):
            pass  # Do not log credentials, predictions, or labels.

    return ThreadingHTTPServer((host, port), Handler)


class LabClient:
    def __init__(self, url, session):
        self.url = url.rstrip("/")
        self.session = session

    def call(self, route, **body):
        return request(self.url, route, self.session["token"], {"run_id": self.session["run_id"], **body})


def request(url, route, token, body):
    from urllib.parse import urlparse

    target = url.rstrip("/") + "/" + route
    req = urllib.request.Request(target, data=json.dumps(body, allow_nan=False).encode(),
                                 headers={"Content-Type": "application/json", "Authorization": "Bearer " + token})
    # Bypass ambient HTTP_PROXY for loopback lab servers so local episodes never route via external proxies.
    host = (urlparse(target).hostname or "").lower()
    opener = (urllib.request.build_opener(urllib.request.ProxyHandler({}))
              if host in {"127.0.0.1", "localhost", "::1"} else urllib.request.build_opener())
    try:
        with opener.open(req, timeout=60) as response:
            return json.load(response)
    except urllib.error.HTTPError as exc:
        raw_err = exc.read().decode("utf-8", errors="replace").strip()
        try:
            parsed = json.loads(raw_err)
            message = parsed.get("error", "lab request failed") if isinstance(parsed, dict) else (raw_err or "lab request failed")
        except json.JSONDecodeError:
            message = raw_err or "lab request failed"
        if exc.code == 403:
            raise PermissionError(message) from None
        raise LabError(message) from None


class LocalClient:
    """Trusted fixture/calibration adapter. Never give this object to an external agent."""
    def __init__(self, lab, session):
        self.lab, self.session = lab, session

    def call(self, route, **body):
        return ROUTES[route](self.lab, self.session["run_id"], body)
