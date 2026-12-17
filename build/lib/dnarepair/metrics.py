"""The one scoring function the mechanistic notebooks need.

Copied from cell-sentence-lab rather than shared, so that neither
repository depends on the other. It is six lines; a shared package
between two repositories would cost more than the duplication does.
"""
from __future__ import annotations

import numpy as np

__all__ = ["pearson_delta"]


def pearson_delta(pred_delta, true_delta) -> float:
    """Correlation between predicted and observed change from control.

    Rewards getting the *shape* of the response right. Ignores amplitude
    entirely: a prediction scaled by 0.1 scores identically to one scaled by
    10. That blind spot is exactly why a model can post a respectable
    Pearson delta while being useless for deciding a dose.

    Returns 0.0 when either vector is constant, since correlation is
    undefined there.
    """
    p = np.asarray(pred_delta, dtype=float).ravel()
    t = np.asarray(true_delta, dtype=float).ravel()
    if p.shape != t.shape:
        raise ValueError(f"shape mismatch: {p.shape} vs {t.shape}")
    if p.std() == 0 or t.std() == 0:
        return 0.0
    return float(np.corrcoef(p, t)[0, 1])
