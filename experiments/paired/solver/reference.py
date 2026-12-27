"""Isolate post-braking recovery by prescribing one common approach and brake."""

from types import SimpleNamespace
import numpy as np
from . import elbows
from .plant import B, D
from offset_recovery.dynamics import rollout


def setup():
    return SimpleNamespace(radius=B, separation=D)


def approach(world, z, g, lags, heading_deg=None):
    assert not any(lags) and not any(heading_deg)
    x = np.zeros((6, 3, 3))
    x[:, 0] = z
    u = np.zeros((16, 6, 3))
    u[:, :, 0] = 5.8 * np.repeat([1, -1, -1, 1], 4)[:, None] * np.sign(g[:, 0])
    q = rollout(x, u)
    assert elbows.tube(q, u) and abs(q[-1, :, 1:]).max() < 1e-9
    return q, u, 8
