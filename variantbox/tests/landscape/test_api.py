import asyncio
import json
import sys
import threading
import urllib.request

import pytest

from variantbox.api import LabClient, http_server, request
from variantbox.episode import run_episode
from variantbox.evaluate import evaluate
from variantbox.lab import LabError


@pytest.fixture
def http_lab(landscape):
    cfg, lab = landscape
    server = http_server(lab, port=0, admin_token="operator-secret")
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield cfg, lab, f"http://127.0.0.1:{server.server_port}"
    server.shutdown()
    server.server_close()
    thread.join()


def test_http_auth_and_no_private_routes(http_lab):
    _, lab, url = http_lab
    first = request(url, "create_run", "operator-secret", {"policy": "adaptive"})
    second = request(url, "create_run", "operator-secret", {})
    with pytest.raises(PermissionError):
        request(url, "create_run", first["token"], {})
    with pytest.raises(PermissionError):
        LabClient(url, {"run_id": first["run_id"], "token": second["token"]}).call("observations")
    client = LabClient(url, first)
    assert client.call("observations") == []
    for route in ("evaluate", "list_runs", "truth", "export_all", "mark_scored"):
        with pytest.raises(LabError, match="unknown route"):
            client.call(route)


def test_complete_http_episode(http_lab):
    cfg, _, url = http_lab
    session = request(url, "create_run", "operator-secret", {"policy": "adaptive"})
    run_episode(cfg.path("public"), LabClient(url, session), "adaptive")
    assert evaluate(cfg, session["run_id"], bootstrap=0)["audit"]["shared_engine_replay"]


def test_mcp_protocol_and_shared_submission(http_lab, tmp_path):
    pytest.importorskip("mcp")
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client
    cfg, lab, url = http_lab
    session = request(url, "create_run", "operator-secret", {"policy": "llm"})
    credentials = tmp_path/"session.json"
    credentials.write_text(json.dumps(session))

    async def check():
        parameters = StdioServerParameters(command=sys.executable, args=["-m", "variantbox", "mcp", "--public", str(cfg.path("public")),
            "--session", str(credentials), "--server-url", url])
        async with stdio_client(parameters) as (read, write):
            async with ClientSession(read, write) as mcp:
                await mcp.initialize()
                tools = {t.name for t in (await mcp.list_tools()).tools}
                assert tools == {"describe_world", "list_variants", "get_budget", "read_observations", "read_notebook", "append_notebook", "purchase_variant", "prediction_preview", "simulate_measurement", "submit_shared_predictions"}
                described = await mcp.call_tool("describe_world", {})
                assert not described.isError
                listed = await mcp.call_tool("list_variants", {"offset": 0, "limit": 2})
                assert not listed.isError
                submitted = await mcp.call_tool("submit_shared_predictions", {})
                assert not submitted.isError
                assert lab.budget(session["run_id"])["state"] == "INITIAL_PREDICTIONS"
                final_note = await mcp.call_tool("append_notebook", {"entry": {"phase": "final", "revision": "Stop without buying measurements."}})
                assert not final_note.isError
                assert not (await mcp.call_tool("submit_shared_predictions", {"kind": "final"})).isError
    asyncio.run(check())
    assert evaluate(cfg, session["run_id"], bootstrap=0)["audit"]["shared_engine_replay"]


def test_llm_workflow_without_paid_calls(landscape):
    from variantbox.api import LocalClient
    cfg, lab = landscape
    session = lab.create_run("llm")
    class Chooser:
        candidate_count, usage = 3, []
        def choose(self, context):
            candidate = context["candidate_suggestions"][0]
            return {"variant_id": candidate["variant_id"], "rationale": "Measure an uncertain substitution to test transfer.",
                    "alternative": "The effect could be specific to this residue.", "implications": "Revise related substitutions.",
                    "expected_outcomes": [{k:v for k,v in forecast.items() if k != "hypothesis_id"} for forecast in candidate["forecasts"]]}
        def update(self, context):
            assert context["returned_result"]["status"] == "observed"
            return {"observed_summary": "Read the returned result.", "revision": "Revise the portable-effect hypothesis.", "next_action": "Test a related residue."}
    run_episode(cfg.path("public"), LocalClient(lab, session), "llm", chooser=Chooser())
    assert evaluate(cfg, session["run_id"], bootstrap=0)["audit"]["shared_engine_replay"]
