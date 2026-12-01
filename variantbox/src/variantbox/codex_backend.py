"""Subscription-backed, text-only scientific decisions through the official Codex CLI."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

from .common import write_json
from .episode import CHOICE_SCHEMA, SYSTEM, UPDATE_SCHEMA

DISABLED_FEATURES = (
    'shell_tool', 'unified_exec', 'code_mode', 'code_mode_host', 'apps', 'plugins',
    'browser_use', 'computer_use', 'in_app_browser', 'view_image', 'multi_agent',
    'multi_agent_v2', 'skill_search', 'goals', 'sleep_tool',
)
API_ENVIRONMENT = {'OPENAI_API_KEY', 'CODEX_API_KEY', 'ANTHROPIC_API_KEY',
                   'OPENAI_BASE_URL', 'CHATGPT_BASE_URL'}


class CodexChooser:
    def __init__(self, model=None, candidate_count=24, usage_path=None, executable='codex', runner=None, timeout=240):
        self.executable = shutil.which(executable) if runner is None else executable
        if not self.executable:
            raise RuntimeError('Codex CLI not found; install Codex and run codex login with ChatGPT')
        self.runner = runner or subprocess.run
        self.requested_model = model
        self.model = model or 'codex-default'
        self.candidate_count, self.timeout = candidate_count, timeout
        self.usage_path = Path(usage_path) if usage_path is not None else None
        self.usage = []
        if self.usage_path is not None and self.usage_path.exists():
            saved = json.loads(self.usage_path.read_text())
            recorded = saved.get('api_usage', [])
            saved_backend = saved.get('backend') or ('codex' if recorded and all(u.get('backend') == 'codex' for u in recorded) else None)
            if saved_backend != 'codex' or saved.get('model') != self.model:
                raise ValueError('usage file belongs to a different backend or model')
            self.usage = saved.get('api_usage', [])
        self.environment = {k: v for k, v in os.environ.items() if k not in API_ENVIRONMENT}
        status = self.runner([self.executable, 'login', 'status'], capture_output=True, text=True,
                             env=self.environment, timeout=30)
        if status.returncode or 'Logged in using ChatGPT' not in status.stdout + status.stderr:
            raise RuntimeError('Codex must be signed in with ChatGPT; API-key authentication is not used by this backend')

    def _call(self, name, schema, context):
        # Never run in the operator project: only the response schema exists in this scratch directory.
        with tempfile.TemporaryDirectory(prefix='variantbox-decision-') as folder:
            scratch = Path(folder)
            schema_path = scratch / 'schema.json'
            schema_path.write_text(json.dumps(schema))
            command = [self.executable, 'exec', '--ignore-user-config', '--ephemeral', '--skip-git-repo-check',
                       '--sandbox', 'read-only', '-c', 'forced_login_method="chatgpt"',
                       '-c', 'web_search="disabled"', '-c', 'model_reasoning_effort="medium"',
                       '--output-schema', str(schema_path), '--json']
            for feature in DISABLED_FEATURES:
                command += ['--disable', feature]
            if self.requested_model:
                command += ['--model', self.requested_model]
            command += ['-']
            prompt = (SYSTEM + '\n\nReturn the ' + name + ' decision as JSON matching the output schema. '
                      'Use no tools, do not inspect files, and do not retrieve source data.\n'
                      + json.dumps(context, allow_nan=False))
            response = self.runner(command, input=prompt, text=True, capture_output=True,
                                   cwd=scratch, env=self.environment, timeout=self.timeout)
        events = []
        for line in response.stdout.splitlines():
            if line.strip():
                events.append(json.loads(line))
        usage = next((e['usage'] for e in reversed(events) if e.get('type') == 'turn.completed'), None)
        if usage is not None:
            self.usage.append({'backend': 'codex', 'auth': 'chatgpt', 'decision': name, **usage})
            if self.usage_path is not None:
                write_json(self.usage_path, {'backend': 'codex', 'auth': 'chatgpt', 'model': self.model,
                           'calls': len(self.usage), 'api_usage': self.usage})
        if response.returncode:
            errors = [e.get('message') or e.get('error') for e in events if e.get('type') in ('error', 'turn.failed')]
            raise RuntimeError('Codex request failed; no API fallback: ' + str(errors or response.stderr[-1500:]))
        messages = []
        for event in events:
            item = event.get('item', {})
            item_type = item.get('type')
            if item_type and item_type not in ('agent_message', 'reasoning', 'error'):
                raise RuntimeError('Unexpected Codex tool activity; discard this run: ' + item_type)
            if event.get('type') == 'item.completed' and item_type == 'agent_message':
                messages.append(item['text'])
        if not messages or usage is None:
            raise RuntimeError('Codex returned no completed structured decision')
        result = json.loads(messages[-1])
        if not isinstance(result, dict):
            raise ValueError('Codex decision must be a JSON object')
        return result

    def choose(self, context):
        return self._call('choose_experiment', CHOICE_SCHEMA, context)

    def update(self, context):
        return self._call('update_interpretation', UPDATE_SCHEMA, context)
