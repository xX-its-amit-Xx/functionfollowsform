"""Private variant oracle. SQLite is authoritative; agents cannot access the ledger."""
from __future__ import annotations

import hashlib
import hmac
import json
import math
import secrets
import sqlite3
import threading
import uuid
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from .schemas import RunState
from .common import canonical, digest, manifest
from .schemas import LandscapeNote

SCHEMA = """
CREATE TABLE IF NOT EXISTS metadata(key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS runs(
 run_id TEXT PRIMARY KEY, token_hash TEXT NOT NULL, policy TEXT NOT NULL, seed INTEGER NOT NULL,
 state TEXT NOT NULL, total INTEGER NOT NULL, spent INTEGER NOT NULL, settings TEXT NOT NULL, created TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS events(
 seq INTEGER PRIMARY KEY AUTOINCREMENT, run_id TEXT NOT NULL, event_id TEXT UNIQUE NOT NULL,
 body TEXT NOT NULL, sha256 TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS reveals(
 run_id TEXT NOT NULL, variant_id TEXT NOT NULL, event_id TEXT NOT NULL, payload TEXT NOT NULL,
 PRIMARY KEY(run_id, variant_id));
CREATE TABLE IF NOT EXISTS notes(
 seq INTEGER PRIMARY KEY AUTOINCREMENT, run_id TEXT NOT NULL, entry_id TEXT UNIQUE NOT NULL,
 phase TEXT NOT NULL, body TEXT NOT NULL, sha256 TEXT NOT NULL, consumed INTEGER NOT NULL DEFAULT 0);
CREATE TABLE IF NOT EXISTS snapshots(
 run_id TEXT NOT NULL, kind TEXT NOT NULL, spent INTEGER NOT NULL, body TEXT NOT NULL, sha256 TEXT NOT NULL,
 PRIMARY KEY(run_id,kind,spent));
"""


def _now():
    return datetime.now(timezone.utc).isoformat()


class LabError(ValueError):
    """Errors intentionally safe to expose to an agent."""


class LandscapeLab:
    def __init__(self, public: Path, private: Path):
        self.public, self.private = Path(public), Path(private)
        self.manifest = manifest(self.public)
        self.variants = set(pd.read_csv(self.public / "variants.csv").variant_id)
        self.assays = self.manifest["assays"]
        self.targets = {(v, a) for v in self.variants for a in self.assays}
        availability = pd.read_csv(self.public / "availability.csv")
        self.menu = set(availability.variant_id)
        raw = json.loads((self.private / "measurements.json").read_text())["observations"]
        if {(o["variant_id"], o["assay_id"]) for o in raw} != set(zip(availability.variant_id, availability.assay_id)):
            raise ValueError("private/public availability mismatch")
        self._values = {}
        for obs in raw:
            self._values.setdefault(obs["variant_id"], {})[obs["assay_id"]] = obs
        self._lock = threading.RLock()
        self.db = sqlite3.connect(self.private / "ledger.sqlite", check_same_thread=False, isolation_level=None, timeout=30)
        self.db.execute("PRAGMA journal_mode=WAL")
        self.db.executescript(SCHEMA)
        fingerprint = digest({"manifest": self.manifest, "measurements": raw})
        with self._transaction():
            row = self.db.execute("SELECT value FROM metadata WHERE key='bundle'").fetchone()
            if row and row[0] != fingerprint:
                raise ValueError("dataset changed since ledger creation; create a new version")
            self.db.execute("INSERT OR IGNORE INTO metadata VALUES('bundle',?)", (fingerprint,))

    def close(self):
        self.db.close()

    @contextmanager
    def _transaction(self):
        with self._lock:
            self.db.execute("BEGIN IMMEDIATE")
            try:
                yield
            except BaseException:
                self.db.execute("ROLLBACK")
                raise
            else:
                self.db.execute("COMMIT")

    def _run(self, run_id):
        row = self.db.execute("SELECT state,total,spent,settings,token_hash,policy,seed FROM runs WHERE run_id=?", (run_id,)).fetchone()
        if not row:
            raise LabError("unknown run")
        return dict(zip(("state", "total", "spent", "settings", "token_hash", "policy", "seed"), row))

    def _event(self, run_id, kind, payload):
        previous = self.db.execute("SELECT sha256 FROM events WHERE run_id=? ORDER BY seq DESC LIMIT 1", (run_id,)).fetchone()
        event_id = "ev_" + uuid.uuid4().hex
        body = canonical({"event_id": event_id, "timestamp": _now(), "kind": kind, "payload": payload,
                          "previous_sha256": previous[0] if previous else None})
        self.db.execute("INSERT INTO events(run_id,event_id,body,sha256) VALUES(?,?,?,?)",
                        (run_id, event_id, body, hashlib.sha256(body.encode()).hexdigest()))
        return event_id

    def _state(self, run_id, state):
        self.db.execute("UPDATE runs SET state=? WHERE run_id=?", (state, run_id))

    def _revealed_ids(self, run_id):
        return [v for (v,) in self.db.execute("SELECT variant_id FROM reveals WHERE run_id=? ORDER BY rowid", (run_id,))]

    def _has_final_note(self, run_id):
        return self.db.execute("SELECT 1 FROM notes WHERE run_id=? AND phase='final'", (run_id,)).fetchone() is not None

    def _checkpoint_due(self, run_id, run):
        return run["spent"] in json.loads(run["settings"])["budget"]["checkpoints"] and not self.db.execute(
            "SELECT 1 FROM snapshots WHERE run_id=? AND kind='checkpoint' AND spent=?", (run_id, run["spent"])).fetchone()

    def create_run(self, policy="external", seed=0, *, engine=None, credits=None, checkpoints=None, calibration=False):
        """Operator method. Target settings cannot be overridden by an agent."""
        if not isinstance(policy, str) or not policy.strip() or len(policy) > 100:
            raise LabError("invalid policy label")
        budget = dict(self.manifest["budget"])
        if any(x is not None for x in (engine, credits, checkpoints)):
            if not calibration or self.manifest["role"] != "calibration":
                raise LabError("only development datasets permit setting overrides")
            budget = {"credits": credits if credits is not None else budget["credits"],
                      "checkpoints": checkpoints if checkpoints is not None else budget["checkpoints"]}
        total, cps = budget["credits"], budget["checkpoints"]
        if type(total) is not int or not 0 <= total <= len(self.menu) or not cps or cps != sorted(set(cps)) or cps[0] != 0 or cps[-1] != total:
            raise LabError("invalid budget or checkpoint schedule")
        if any(type(c) is not int or not 0 <= c <= total for c in cps):
            raise LabError("invalid checkpoint")
        settings = {"schema": self.manifest["schema"], "dataset_hash": self.manifest["dataset_hash"],
                    "public_manifest_hash": digest(self.manifest), "budget": budget,
                    "engine": engine if engine is not None else self.manifest["engine"]}
        token, run_id = secrets.token_urlsafe(32), "run_" + uuid.uuid4().hex
        with self._transaction():
            self.db.execute("INSERT INTO runs VALUES(?,?,?,?,?,?,?,?,?)", (run_id, hashlib.sha256(token.encode()).hexdigest(),
                policy, int(seed), RunState.INITIALIZED.value, total, 0, canonical(settings), _now()))
            self._event(run_id, "created", {"policy": policy, "seed": int(seed), "settings": settings})
        return {"run_id": run_id, "token": token, "settings": settings}

    def authenticate(self, run_id, token):
        with self._lock:
            try:
                expected = self._run(run_id)["token_hash"]
            except LabError:
                raise PermissionError("invalid run credentials") from None
            if not isinstance(token, str) or not hmac.compare_digest(expected, hashlib.sha256(token.encode()).hexdigest()):
                raise PermissionError("invalid run credentials")

    def budget(self, run_id):
        with self._lock:
            run = self._run(run_id)
            return {"run_id": run_id, "state": run["state"], "total": run["total"], "spent": run["spent"],
                    "policy": run["policy"], "seed": run["seed"],
                    "remaining": run["total"]-run["spent"], "settings": json.loads(run["settings"]),
                    "checkpoint_due": self._checkpoint_due(run_id, run)}

    def observations(self, run_id):
        with self._lock:
            self._run(run_id)
            return [json.loads(p) for (p,) in self.db.execute("SELECT payload FROM reveals WHERE run_id=? ORDER BY rowid", (run_id,))]

    def notebook(self, run_id):
        with self._lock:
            self._run(run_id)
            return [{"entry_id": entry, "sha256": sha, **json.loads(body)} for entry, sha, body in self.db.execute(
                "SELECT entry_id,sha256,body FROM notes WHERE run_id=? ORDER BY seq", (run_id,))]

    def append_note(self, run_id, entry):
        entry = LandscapeNote.model_validate(entry).model_dump(mode="json")
        phase = entry["phase"]
        with self._transaction():
            run = self._run(run_id)
            state = run["state"]
            if state in ("SUBMITTED", "SCORED") or self._has_final_note(run_id):
                raise LabError("notebook is frozen")
            if phase == "initial":
                if state != "INITIALIZED" or self.db.execute("SELECT 1 FROM notes WHERE run_id=?", (run_id,)).fetchone():
                    raise LabError("initial note already recorded or predictions already submitted")
            elif phase == "pre":
                if state not in ("INITIAL_PREDICTIONS", "UPDATED"):
                    raise LabError("pre-registration requires initial predictions and the latest update")
                if self._checkpoint_due(run_id, run):
                    raise LabError("checkpoint required before the next experiment")
                if run["spent"] >= run["total"]:
                    raise LabError("budget exhausted")
                variant = (entry["planned_experiment"] or {}).get("variant_id")
                if variant not in self.menu or variant in self._revealed_ids(run_id):
                    raise LabError("choose an unpurchased measured variant")
                outcomes = entry["predicted_outcomes"]
                if len(outcomes) != len(self.assays) or {o["assay_id"] for o in outcomes} != set(self.assays):
                    raise LabError("provide one numerical expectation for each assay")
                if any(o["predicted_score"] is None or not math.isfinite(o["predicted_score"]) or not o["expectation"].strip() for o in outcomes):
                    raise LabError("expectations must be finite and explained")
                if not entry["rationale"].strip() or not any(x.strip() for x in entry["alternatives"]) or not entry["next_action"].strip():
                    raise LabError("rationale, alternative explanation, and implications for other predictions required")
            elif phase == "post":
                if state != "OBSERVED":
                    raise LabError("post entry requires a new observation")
                last = self.db.execute("SELECT event_id FROM reveals WHERE run_id=? ORDER BY rowid DESC LIMIT 1", (run_id,)).fetchone()
                if not last or last[0] != entry["result_event_id"] or not entry["revision"].strip() or not (entry["observed_summary"] or "").strip():
                    raise LabError("post entry must summarize and cite the latest result and state a revision")
            elif phase == "final":
                if state not in ("INITIAL_PREDICTIONS", "UPDATED") or self._checkpoint_due(run_id, run):
                    raise LabError("complete updates and required checkpoints before the final entry")
                if not entry["revision"].strip():
                    raise LabError("final interpretation required")
            entry_id, body = "nb_" + uuid.uuid4().hex, canonical(entry)
            self.db.execute("INSERT INTO notes(run_id,entry_id,phase,body,sha256) VALUES(?,?,?,?,?)",
                            (run_id, entry_id, phase, body, hashlib.sha256(body.encode()).hexdigest()))
            if phase in ("pre", "post"):
                self._state(run_id, "PRE_REGISTERED" if phase == "pre" else "UPDATED")
            self._event(run_id, "notebook", {"entry_id": entry_id, "phase": phase, "sha256": hashlib.sha256(body.encode()).hexdigest()})
            return {"ok": True, "entry_id": entry_id}

    def purchase(self, run_id, variant_id, pre_entry_id=None):
        with self._transaction():
            run = self._run(run_id)
            hit = self.db.execute("SELECT payload FROM reveals WHERE run_id=? AND variant_id=?", (run_id, variant_id)).fetchone()
            if hit:
                return {**json.loads(hit[0]), "charge": 0, "cached": True, "remaining": run["total"]-run["spent"]}
            result = {"variant_id": variant_id, "charge": 0, "cached": False, "remaining": run["total"]-run["spent"]}
            if variant_id not in self.variants:
                return {**result, "status": "invalid"}
            if variant_id not in self.menu:
                return {**result, "status": "not_measured"}
            if run["state"] in ("INITIALIZED", "SUBMITTED", "SCORED") or self._has_final_note(run_id):
                return {**result, "status": "wrong_state"}
            if run["state"] == "OBSERVED":
                return {**result, "status": "update_required"}
            if run["spent"] >= run["total"]:
                return {**result, "status": "budget_exhausted"}
            if self._checkpoint_due(run_id, run):
                return {**result, "status": "checkpoint_required"}
            pre = self.db.execute("SELECT entry_id,body,consumed FROM notes WHERE run_id=? AND phase='pre' ORDER BY seq DESC LIMIT 1", (run_id,)).fetchone()
            if run["state"] != "PRE_REGISTERED" or not pre or pre[0] != pre_entry_id or pre[2] or json.loads(pre[1])["planned_experiment"].get("variant_id") != variant_id:
                return {**result, "status": "pre_entry_required"}
            # Only the requested variant's available endpoints are materialized.
            observed = self._values[variant_id]
            observations = [{"variant_id": variant_id, "assay_id": a, "status": "observed", **observed[a]}
                            if a in observed else {"variant_id": variant_id, "assay_id": a, "status": "not_measured"} for a in self.assays]
            event_id = self._event(run_id, "purchase", {"variant_id": variant_id, "pre_entry_id": pre_entry_id, "charge": 1, "spent": run["spent"]+1})
            result.update(status="observed", event_id=event_id, observations=observations, charge=1, remaining=result["remaining"]-1)
            self.db.execute("INSERT INTO reveals VALUES(?,?,?,?)", (run_id, variant_id, event_id, canonical(result)))
            self.db.execute("UPDATE notes SET consumed=1 WHERE entry_id=?", (pre_entry_id,))
            self.db.execute("UPDATE runs SET spent=spent+1,state='OBSERVED' WHERE run_id=?", (run_id,))
            return result

    def _predictions(self, predictions):
        if not isinstance(predictions, list) or len(predictions) != len(self.targets):
            raise LabError("a complete prediction table is required")
        seen, normalized = set(), []
        for p in predictions:
            if not isinstance(p, dict):
                raise LabError("invalid prediction record")
            key = (p.get("variant_id"), p.get("assay_id"))
            score = p.get("score")
            if key not in self.targets or key in seen or type(score) not in (float, int) or not math.isfinite(score):
                raise LabError("duplicate, unexpected, or non-finite prediction")
            seen.add(key)
            normalized.append({"variant_id": key[0], "assay_id": key[1], "score": float(score)})
        return sorted(normalized, key=lambda p: (p["variant_id"], p["assay_id"]))

    def submit(self, run_id, predictions, kind="checkpoint"):
        if kind not in ("checkpoint", "final"):
            raise LabError("invalid submission kind")
        predictions = self._predictions(predictions)
        with self._transaction():
            run = self._run(run_id)
            body = canonical({"spent": run["spent"], "revealed_variants": self._revealed_ids(run_id), "predictions": predictions})
            sha = hashlib.sha256(body.encode()).hexdigest()
            existing = self.db.execute("SELECT sha256 FROM snapshots WHERE run_id=? AND kind=? AND spent=?", (run_id, kind, run["spent"])).fetchone()
            if existing:
                if existing[0] != sha:
                    raise LabError("submission is frozen")
                return {"ok": True, "kind": kind, "spent": run["spent"], "sha256": sha, "cached": True}
            if run["state"] not in ("INITIALIZED", "INITIAL_PREDICTIONS", "UPDATED"):
                raise LabError("complete the observation/update cycle before submitting")
            if kind == "checkpoint" and self._has_final_note(run_id):
                raise LabError("final notebook already frozen")
            if kind == "final" and (not self._has_final_note(run_id) or run["state"] == "INITIALIZED"):
                raise LabError("initial predictions and final notebook entry required")
            self.db.execute("INSERT INTO snapshots VALUES(?,?,?,?,?)", (run_id, kind, run["spent"], body, sha))
            self._event(run_id, "submission", {"kind": kind, "spent": run["spent"], "sha256": sha})
            if kind == "final":
                self._state(run_id, "SUBMITTED")
            elif run["state"] == "INITIALIZED":
                self._state(run_id, "INITIAL_PREDICTIONS")
            return {"ok": True, "kind": kind, "spent": run["spent"], "sha256": sha, "cached": False}
