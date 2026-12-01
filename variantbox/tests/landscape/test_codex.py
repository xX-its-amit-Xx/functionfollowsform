import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from variantbox.codex_backend import CodexChooser


def fake_runner(events, status='Logged in using ChatGPT'):
    calls = []
    def run(command, **kwargs):
        calls.append((command, kwargs))
        if command[1:3] == ['login', 'status']:
            return SimpleNamespace(returncode=0, stdout=status, stderr='')
        return SimpleNamespace(returncode=0, stdout='\n'.join(json.dumps(e) for e in events), stderr='')
    return run, calls


def response_events():
    return [
        {'type': 'item.completed', 'item': {'type': 'agent_message', 'text': '{"variant_id":"G12D"}'}},
        {'type': 'turn.completed', 'usage': {'input_tokens': 100, 'cached_input_tokens': 70, 'output_tokens': 10}},
    ]


def test_subscription_auth_and_text_only_invocation(tmp_path, monkeypatch):
    monkeypatch.setenv('CODEX_API_KEY', 'do-not-forward')
    runner, calls = fake_runner(response_events())
    usage = tmp_path/'usage.json'
    chooser = CodexChooser(runner=runner, usage_path=usage)
    assert chooser.choose({'permitted': 'evidence'}) == {'variant_id': 'G12D'}
    command, kwargs = calls[-1]
    assert 'forced_login_method="chatgpt"' in command
    assert '--ignore-user-config' in command and '--ephemeral' in command
    assert 'shell_tool' in command and 'apps' in command and 'plugins' in command
    assert '--sandbox' in command and command[command.index('--sandbox')+1] == 'read-only'
    assert 'CODEX_API_KEY' not in kwargs['env']
    assert not Path(kwargs['cwd']).exists()  # Scratch directory removed after the response.
    saved = json.loads(usage.read_text())
    assert saved['auth'] == 'chatgpt' and saved['calls'] == 1


def test_api_key_login_is_rejected():
    runner, _ = fake_runner([], status='Logged in using an API key')
    with pytest.raises(RuntimeError, match='ChatGPT'):
        CodexChooser(runner=runner)


def test_tool_activity_is_rejected():
    events = [{'type': 'item.completed', 'item': {'type': 'command_execution', 'command': 'cat hidden'}}] + response_events()
    runner, _ = fake_runner(events)
    with pytest.raises(RuntimeError, match='tool activity'):
        CodexChooser(runner=runner).choose({})


def test_usage_survives_resume(tmp_path):
    usage = tmp_path/'usage.json'
    runner, _ = fake_runner(response_events())
    CodexChooser(runner=runner, usage_path=usage).choose({})
    CodexChooser(runner=runner, usage_path=usage).choose({})
    assert json.loads(usage.read_text())['calls'] == 2
