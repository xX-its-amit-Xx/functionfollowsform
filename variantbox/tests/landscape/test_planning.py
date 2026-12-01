import numpy as np
import pytest

from variantbox.api import LocalClient
from variantbox.cli import main
from variantbox.engine import LandscapeEngine
from variantbox.planning import PlanningSession


def session(landscape):
    cfg, lab = landscape
    credentials = lab.create_run('external')
    return cfg,lab,credentials,PlanningSession(cfg.path('public'),LocalClient(lab,credentials))


def test_preview_is_filtered_and_contains_no_recommendations(landscape):
    _,lab,credentials,planner = session(landscape)
    result = planner.inspect(positions=[2],limit=500)
    assert len(result['predictions']) == 38
    assert all('2' in p['variant_id'] and 'uncertainty' in p for p in result['predictions'])
    assert 'suggestions' not in result and 'acquisition' not in result
    assert lab.budget(credentials['run_id'])['spent'] == 0
    assert lab.observations(credentials['run_id']) == []


def test_hypothetical_calculation_never_buys_or_updates_real_model(landscape):
    cfg,lab,credentials,planner = session(landscape)
    before = planner.predictions()
    candidate = sorted(lab.menu)[0]
    targets = [p['variant_id'] for p in before[:12:2]]
    result = planner.simulate(candidate,{'abundance':1.23},targets)
    assert result['is_measurement'] is False and result['charge'] == 0
    assert planner.predictions() == before
    assert lab.budget(credentials['run_id'])['spent'] == 0
    assert lab.observations(credentials['run_id']) == []
    # An independently updated engine must match the hypothetical posterior.
    other = LandscapeEngine(cfg.path('public'))
    other.update([{'variant_id':candidate,'assay_id':'abundance','score':1.23,'status':'observed'}])
    expected = {p['variant_id']:p['score'] for p in other.predictions() if p['assay_id']=='abundance'}
    for row in result['predictions']:
        assert row['hypothetical_score'] == pytest.approx(expected[row['variant_id']])
        assert row['hypothetical_uncertainty'] <= row['current_uncertainty']+1e-12


def test_planning_reads_only_budget_and_own_observations(landscape):
    cfg,lab = landscape
    credentials = lab.create_run('external')
    client = LocalClient(lab,credentials)
    routes=[]
    class Restricted:
        def call(self,route,**body):
            assert route in ('budget','observations')
            routes.append(route)
            return client.call(route,**body)
    planner = PlanningSession(cfg.path('public'),Restricted())
    candidate = sorted(lab.menu)[0]
    planner.simulate(candidate,{'activity':0.75},[candidate])
    assert routes == ['budget','observations']


def test_unknown_hypothesis_inputs_rejected(landscape):
    _,lab,_,planner = session(landscape)
    candidate = sorted(lab.menu)[0]
    for scores in ({'unknown':1.0},{'activity':float('nan')}):
        with pytest.raises(ValueError):
            planner.simulate(candidate,scores,[candidate])
    with pytest.raises(ValueError):
        planner.inspect(variant_ids=['INVALID'])


def test_subscription_and_api_runner_disabled_before_session_read(tmp_path,capsys,monkeypatch):
    def forbidden(*args,**kwargs):
        raise AssertionError('No provider subprocess may be started')
    monkeypatch.setattr('subprocess.run',forbidden)
    with pytest.raises(SystemExit) as error:
        main(['run','--public',str(tmp_path/'missing'),'--session',str(tmp_path/'missing.json'),
              '--server-url','http://127.0.0.1:8766','--policy','llm'])
    assert error.value.code == 2
    assert 'Agent execution is disabled' in capsys.readouterr().err
