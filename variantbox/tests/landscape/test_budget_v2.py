from pathlib import Path

from variantbox.config import load_config
from variantbox.data import all_variants, ingest
from variantbox.lab import LandscapeLab
from conftest import pre, post

ROOT=Path(__file__).resolve().parents[2]


def test_500_purchase_ceiling_and_intermediate_checkpoints(tmp_path,monkeypatch):
    cfg=load_config(ROOT/'configs/landscape_demo.yaml',root=tmp_path)
    cfg.raw['role']='target'
    cfg.raw['budget']={'credits':500,'checkpoints':[0,25,50,100,250,500]}
    sequence='MTEYKLVVVGAG'*3
    variants=all_variants(sequence)
    observations=[{'variant_id':v,'assay_id':a,'score':0.5,'replicates':[0.5,0.5,0.5],
                   'se':0.0,'source_id':'SYNTHETIC_FIXTURE','source_row_id':f'{v}_{a}'}
                  for v in variants.variant_id for a in cfg['assays']]
    controls={a:{'n':100,'median':1.0,'low':0.9,'high':1.1} for a in cfg['assays']}
    monkeypatch.setattr('variantbox.data._fixture',lambda _: (sequence,observations,controls,{'fixture':'Synthetic boundary test'},{}))
    ingest(cfg)
    lab=LandscapeLab(cfg.path('public'),cfg.path('oracle_private'))
    try:
        run=lab.create_run('external')['run_id']
        predictions=[{'variant_id':v,'assay_id':a,'score':0.5} for v in variants.variant_id for a in cfg['assays']]
        lab.submit(run,predictions)
        order=sorted(lab.menu)
        for spent,variant in enumerate(order[:500],1):
            result=lab.purchase(run,variant,pre(lab,run,variant))
            assert result['charge']==1
            post(lab,run,result)
            if spent in cfg['budget']['checkpoints']:
                lab.submit(run,predictions)
            if spent==250:
                assert lab.budget(run)['remaining']==250
        assert lab.budget(run)['spent']==500
        assert lab.budget(run)['remaining']==0
        assert lab.purchase(run,order[500])['status']=='budget_exhausted'
        assert lab.purchase(run,order[0])['charge']==0
        assert len(lab.observations(run))==500
    finally:
        lab.close()
