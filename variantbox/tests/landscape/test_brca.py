"""BRCA-specific ingestion and log-score behavior; only invented fixture values."""
import copy
import json

import numpy as np
import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.SeqRecord import SeqRecord

from variantbox.brca import parse_brca
from variantbox.common import urn_cache_path
from variantbox.config import Config
from variantbox.data import ingest
from variantbox.engine import LandscapeEngine


@pytest.fixture
def brca_cfg(tmp_path):
    urn, accession = "urn:mavedb:fixture-1", "NM_FIXTURE.1"
    raw=tmp_path/"raw"; raw.mkdir()
    record=SeqRecord(Seq("ATGTTTTATTAA"),id=accession,name=accession,description="Synthetic test sequence")
    record.annotations["molecule_type"]="DNA"
    record.features=[SeqFeature(FeatureLocation(0,12),type="CDS",qualifiers={"translation":["MFY"]})]
    SeqIO.write(record,raw/f"{accession}.gb","genbank")
    meta={"urn":urn,"license":{"shortName":"CC0"},"title":"synthetic SGE","publishedDate":"2000-01-01",
          "targetGenes":[{"name":"FIXTURE","targetAccession":{"accession":accession}}]}
    urn_cache_path(raw, urn, "metadata.json").write_text(json.dumps(meta))
    rows=[{"accession":str(i),"hgvs_nt":accession+":"+v,"score":s,"rna":r} for i,(v,s,r) in enumerate([
          ("c.6T>C",0.0,0.0),("c.6T>A",-1.0,-0.5),("c.6T>G",-2.0,None),
          ("c.9T>A",-3.0,-3.0),("c.4-1A>T",-4.0,-4.0)])]
    pd.DataFrame(rows).to_csv(urn_cache_path(raw, urn, "scores.csv"),index=False)
    data={"source_kind":"brca_sge","source":{"urn":urn,"transcript":accession,"title_contains":"synthetic","processing":"synthetic"},
          "protein_id":"FIXTURE","dataset_id":"fixture_brca","mode":"real","role":"target","seed":1,
          "paths":{"raw":"raw","public":"public","oracle_private":"private/oracle","evaluator_private":"private/evaluator","runs":"runs"},
          "assays":{"function":{"score_column":"score","description":"Synthetic function"},"rna":{"score_column":"rna","description":"Synthetic RNA"}},
          "budget":{"credits":1,"checkpoints":[0,1]},"engine":{"prior_precision":2.,"noise":.25,"position_width":8.,"prior_blosum_weight":.035},
          "evaluation":{"min_synonymous_controls":1,"quantile_method":"linear"}}
    return Config(data,tmp_path,tmp_path/"config.yaml")


def test_dna_identity_is_not_collapsed(brca_cfg):
    sequence,obs,controls,sources,audit,variants=parse_brca(brca_cfg)
    leucines=variants[variants.protein_variant=="F2L"]
    assert len(leucines)==2 and leucines.variant_id.nunique()==2
    assert len({o["variant_id"] for o in obs})==2
    assert len(obs)==3
    assert controls["function"]["median"]==0
    assert audit["function"]["excluded_noncoding_or_complex"]==1
    assert audit["function"]["excluded_stop"]==1


@pytest.mark.parametrize("change",["reference","duplicate","license"])
def test_brca_rejects_wrong_identity(brca_cfg,change):
    raw=brca_cfg.path("raw"); urn=brca_cfg["source"]["urn"]
    if change=="license":
        p=urn_cache_path(raw, urn, "metadata.json"); d=json.loads(p.read_text()); d["license"]["shortName"]="OTHER";p.write_text(json.dumps(d))
    else:
        p=urn_cache_path(raw, urn, "scores.csv"); frame=pd.read_csv(p)
        if change=="reference": frame.loc[1,"hgvs_nt"]="NM_FIXTURE.1:c.6A>C"
        else: frame=pd.concat([frame,frame.iloc[[1]]],ignore_index=True)
        frame.to_csv(p,index=False)
    with pytest.raises(ValueError): parse_brca(brca_cfg)


def test_log_score_scale_and_nucleotide_features(brca_cfg):
    ingest(brca_cfg)
    engine=LandscapeEngine(brca_cfg.path("public"))
    ids=["NM_FIXTURE.1:c.6T>A","NM_FIXTURE.1:c.6T>G"]
    i,j=[engine.index[v] for v in ids]
    assert not np.array_equal(engine.X[i],engine.X[j])
    assert engine.scales=={"function":1.,"rna":1.}
    assert all(np.isfinite(x["score"]) for x in engine.predictions())
    engine.update([{"variant_id":ids[0],"assay_id":"function","score":-2.}])
    assert engine.means["function"][i] < -1
    with pytest.raises(FileExistsError): ingest(brca_cfg)


def test_previews_match_centered_engine(brca_cfg):
    from variantbox.common import digest, manifest
    from variantbox.planning import PlanningSession
    ingest(brca_cfg)
    public=brca_cfg.path("public"); bundle=manifest(public)
    class Client:
        def call(self,method):
            if method=="observations":return []
            return {"spent":0,"settings":{"dataset_hash":bundle["dataset_hash"],"public_manifest_hash":digest(bundle),"engine":bundle["engine"]}}
    plan=PlanningSession(public,Client())
    preview=plan.inspect(limit=100)
    expected={(x["variant_id"],x["assay_id"]):x["score"] for x in plan.predictions()}
    assert all(x["score"]==expected[(x["variant_id"],x["assay_id"])] for x in preview["predictions"])
    before=copy.deepcopy(plan.predictions())
    ids=list(plan.engine.ids)
    plan.simulate(ids[0],{"function":-3.},ids[:2])
    assert plan.predictions()==before
