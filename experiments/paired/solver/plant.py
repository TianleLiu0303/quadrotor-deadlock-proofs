"""Bounded constant horizontal position bias. Truth never enters proposals or the gate."""

import numpy as np
from . import simulation as sim
from . import elbows
from pathlib import Path
import json

DT = 0.075
HS = 0.005
E = 0.005
TRACK = 0.0025
R = E + TRACK
D = 0.27 + 2 * R
B = 0.1 + R
LIMIT = 8.5


def dump(path, x):
    Path(path).write_text(
        json.dumps(
            x,
            default=lambda a: a.item() if isinstance(a, np.generic) else str(a),
            allow_nan=False,
            sort_keys=True,
        )
        + "\n"
    )


def hold(p, n):
    a = np.zeros((n, 6, 4, 3))
    a[:, :, 0] = p
    return a


def reference(q, u, steps=15):
    t = (np.arange(steps) * DT / steps)[:, None, None, None]
    p, v, a = [q[None, :-1, :, i] for i in range(3)]
    j = u[None]
    c = 15 / steps
    arr = np.stack(
        [
            p + t * (v + t * (a / 2 + t * j / 6)),
            c * (v + t * (a + t * j / 2)),
            c * c * (a + t * j),
            np.broadcast_to(c**3 * j, (steps, *u.shape)),
        ],
        axis=3,
    )
    return arr.transpose(1, 0, 2, 3, 4).reshape(-1, 6, 4, 3)


def track(case, ref, sub=2):
    state = np.zeros((6, 17))
    state[:, 6] = 1
    state[:, 13:] = 0.032 * 9.81 / 4
    state[:, :3] = case["physical"]
    noise = np.broadcast_to(case["bias"], (len(ref), 6, 3)).copy()
    return sim.fly(state, ref, noise, sub=sub)[0]


def read(case, actual):
    return np.asarray(actual)[:, :3] + np.array(case["bias"])


def endpoints(g):
    q = g.copy()
    offset = elbows.center(g[:, 0])
    q[:, 1] = np.sign(np.round(q[:, 1] - offset, 5)) * (D + 0.005) + offset
    assert np.max(np.linalg.norm(q - g, axis=1)) + R < 0.08
    return q
