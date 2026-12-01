"""Label-blind planning: inspect or simulate the shared model using purchased data only."""
from __future__ import annotations

import threading
from pathlib import Path

import numpy as np

from .common import digest, manifest
from .engine import LandscapeEngine


class PlanningSession:
    def __init__(self, public: Path, client):
        self.public, self.client = Path(public), client
        self.bundle = manifest(self.public)
        self.engine = None
        self._lock = threading.RLock()

    def _refresh(self):
        budget = self.client.call('budget')
        settings = budget['settings']
        if settings['dataset_hash'] != self.bundle['dataset_hash'] or settings['public_manifest_hash'] != digest(self.bundle):
            raise ValueError('session does not match this public bundle')
        self.engine = self.engine or LandscapeEngine(self.public, settings['engine'])
        for result in self.client.call('observations'):
            self.engine.update(result['observations'])
        return budget

    def _indices(self, variant_ids=None, positions=None):
        engine = self.engine
        if variant_ids is not None and any(v not in engine.index for v in variant_ids):
            raise ValueError('unknown variant')
        if positions is not None and any(type(p) is not int or p < 1 or p > int(engine.variants.pos.max()) for p in positions):
            raise ValueError('unknown residue position')
        mask = np.ones(len(engine.ids), dtype=bool)
        if variant_ids is not None:
            mask &= np.array([v in set(variant_ids) for v in engine.ids])
        if positions is not None:
            mask &= engine.variants.pos.isin(positions).to_numpy()
        return np.flatnonzero(mask)

    def inspect(self, offset=0, limit=100, variant_ids=None, positions=None):
        if offset < 0 or not 1 <= limit <= 500:
            raise ValueError('offset must be nonnegative; limit must be 1..500')
        with self._lock:
            budget = self._refresh()
            indices = self._indices(variant_ids, positions)
            rows = []
            for i in indices:
                for assay in self.engine.assays:
                    rows.append({'variant_id':self.engine.ids[i], 'assay_id':assay,
                        'score':float(self.engine.means[assay][i]*self.engine.scales[assay]+self.engine.centers[assay]),
                        'uncertainty':float(np.sqrt(self.engine.variances[assay][i])*self.engine.scales[assay])})
            return {'source':'current shared model; these are predictions, not assay measurements',
                    'predictions':rows[offset:offset+limit], 'total_predictions':len(rows), 'credits_spent':budget['spent']}

    def simulate(self, variant_id, hypothetical_scores, target_variant_ids):
        if not target_variant_ids or len(target_variant_ids) > 100:
            raise ValueError('specify 1..100 target variants to inspect')
        with self._lock:
            budget = self._refresh()
            engine = self.engine
            if variant_id not in engine.index or not hypothetical_scores:
                raise ValueError('provide a known variant and at least one hypothetical assay score')
            if any(a not in engine.assays or type(y) not in (float,int) or not np.isfinite(y) for a,y in hypothetical_scores.items()):
                raise ValueError('hypothetical scores must be finite and use known assays')
            indices = self._indices(target_variant_ids)
            i = engine.index[variant_id]
            rows = []
            for assay, y in hypothetical_scores.items():
                if (variant_id,assay) in engine.seen:
                    raise ValueError('this assay result has already been purchased')
                projection = engine.covariances[assay] @ engine.X[i]
                denominator = engine.noise2 + engine.X[i] @ projection
                kernel = engine.X[indices] @ projection
                delta = kernel*(((y-engine.centers[assay])/engine.scales[assay]-engine.means[assay][i])/denominator)
                after_variance = np.maximum(engine.variances[assay][indices]-kernel**2/denominator,0)
                for j,k in enumerate(indices):
                    rows.append({'variant_id':engine.ids[k], 'assay_id':assay,
                                 'current_score':float(engine.means[assay][k]*engine.scales[assay]+engine.centers[assay]),
                                 'hypothetical_score':float((engine.means[assay][k]+delta[j])*engine.scales[assay]+engine.centers[assay]),
                                 'current_uncertainty':float(np.sqrt(engine.variances[assay][k])*engine.scales[assay]),
                                 'hypothetical_uncertainty':float(np.sqrt(after_variance[j])*engine.scales[assay])})
            return {'is_measurement':False, 'charge':0, 'source':'agent-supplied hypothetical outcomes; model calculation only',
                    'variant_id':variant_id, 'hypothetical_scores':hypothetical_scores,
                    'predictions':rows, 'credits_spent':budget['spent']}

    def predictions(self):
        with self._lock:
            self._refresh()
            return self.engine.predictions()
