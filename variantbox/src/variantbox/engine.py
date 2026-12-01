"""Shared sequence-only Bayesian linear engine, updated only by purchased observations.

Exact rank-one posterior updates keep sequential experiment selection inexpensive.
No target landscape, literature lookup, fitted external model, or random initialization.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .sequtil import CHARGE, KD, VOL, blosum62
from .common import AMINO_ACIDS, manifest


def features(variants, sequence_length, width):
    """Sequence identity, substitution properties, exact positions and smooth positions."""
    pos = variants.pos.to_numpy()
    wt, alt = variants.wt_aa.to_numpy(), variants.alt_aa.to_numpy()
    props = np.array([[blosum62(w, a)/5, (KD[a]-KD[w])/5, (VOL[a]-VOL[w])/100,
                       CHARGE.get(a, 0)-CHARGE.get(w, 0), float(a == "P"), float(a == "G")]
                      for w, a in zip(wt, alt)])
    centers = np.arange(1, sequence_length+width, width)
    smooth = np.exp(-0.5*((pos[:, None]-centers)/width)**2)
    exact = (pos[:, None] == np.arange(1, sequence_length+1)).astype(float)
    one_hot = np.concatenate([(wt[:, None] == list(AMINO_ACIDS)).astype(float),
                              (alt[:, None] == list(AMINO_ACIDS)).astype(float)], axis=1)
    matrix = np.concatenate([np.ones((len(variants), 1))*0.3, props*0.4, one_hot*0.4, exact*0.8,
                             smooth*0.4, smooth*props[:, 1:2]*0.3, smooth*props[:, 2:3]*0.3], axis=1)
    if "nt_pos" in variants:
        dna = np.concatenate([(variants.wt_nt.to_numpy()[:, None] == list("ACGT")).astype(float),
                              (variants.alt_nt.to_numpy()[:, None] == list("ACGT")).astype(float),
                              (variants.codon_phase.to_numpy()[:, None] == [0, 1, 2]).astype(float)], axis=1)
        matrix = np.concatenate([matrix, dna*0.4], axis=1)
        # Removing identically zero columns preserves the kernel and avoids unused protein positions.
        matrix = matrix[:, np.any(matrix != 0, axis=0)]
    return matrix


class LandscapeEngine:
    def __init__(self, public: Path, settings=None):
        self.manifest = manifest(Path(public))
        settings = settings or self.manifest["engine"]
        if any(not np.isfinite(float(v)) for v in settings.values()):
            raise ValueError("non-finite engine parameter")
        if settings["prior_precision"] <= 0 or settings["noise"] <= 0 or settings["position_width"] <= 0:
            raise ValueError("precision, noise and width must be positive")
        self.variants = pd.read_csv(Path(public) / "variants.csv")
        self.ids = self.variants.variant_id.tolist()
        self.index = {v: i for i, v in enumerate(self.ids)}
        self.assays = self.manifest["assays"]
        info = json.loads((Path(public) / "assays.json").read_text())
        self.scales = {a: info[a].get("model_scale", max(abs(info[a]["synonymous_median"]), 1e-6)) for a in self.assays}
        self.centers = {a: info[a].get("model_center", 0.0) for a in self.assays}
        if any(not np.isfinite(v) or v <= 0 for v in self.scales.values()):
            raise ValueError("invalid assay scale")
        self.X = features(self.variants, int(self.variants.pos.max()), settings["position_width"])
        prior = np.array([1+settings["prior_blosum_weight"]*blosum62(w, a) for w, a in zip(self.variants.wt_aa, self.variants.alt_aa)])
        self.prior = prior
        self.noise2 = settings["noise"]**2
        self.means = {a: prior.copy()-1+info[a].get("model_baseline", 1.0) for a in self.assays}
        initial = np.einsum("ij,ij->i", self.X, self.X)/settings["prior_precision"]
        self.variances = {a: initial.copy() for a in self.assays}
        self.covariances = {a: np.eye(self.X.shape[1])/settings["prior_precision"] for a in self.assays}
        self.seen = set()

    def update(self, observations):
        for obs in observations:
            if obs.get("status", "observed") != "observed":
                continue
            key = (obs["variant_id"], obs["assay_id"])
            if key in self.seen:
                continue
            i, a = self.index[key[0]], key[1]
            y = (float(obs["score"])-self.centers[a])/self.scales[a]
            if not np.isfinite(y):
                raise ValueError("non-finite purchased observation")
            x, covariance = self.X[i], self.covariances[a]
            projected = covariance @ x
            denominator = self.noise2 + x @ projected
            kernel = self.X @ projected
            self.means[a] += kernel*((y-self.means[a][i])/denominator)
            self.variances[a] = np.maximum(self.variances[a]-kernel**2/denominator, 0)
            self.covariances[a] -= np.outer(projected, projected)/denominator
            self.seen.add(key)

    def predictions(self):
        return [{"variant_id": v, "assay_id": a, "score": float(self.means[a][i]*self.scales[a]+self.centers[a])}
                for i, v in enumerate(self.ids) for a in self.assays]

    def acquisition(self, availability):
        values = np.zeros(len(self.ids))
        counts = np.zeros(len(self.ids))
        for a in self.assays:
            indices = np.array([self.index[v] for v in availability[a]], dtype=int)
            # Uncertainty with a small, outcome-dependent weight for changed expectations.
            values[indices] += self.variances[a][indices]*(1+0.25*np.abs(self.means[a][indices]-self.prior[indices]))
            counts[indices] += 1
        return np.sqrt(values/np.maximum(counts, 1))
