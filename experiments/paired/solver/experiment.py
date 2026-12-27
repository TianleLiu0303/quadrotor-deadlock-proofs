"""Paired timed six-process recovery. Bias is available only to simulated sensors."""

import numpy as np
from .plant import DT, LIMIT, endpoints
from . import elbows
from time import perf_counter as clock
from math import ceil
from offset_recovery.dynamics import rollout
from . import actors
from hashlib import sha256


def verified(w, q, u):
    return elbows.tube(q, u)


def plan(w, park, z, g, arm, prep, rtt):
    t = clock()
    actors.RTT = rtt
    rec = dict(arm=arm, prep=prep)
    dest = endpoints(g)
    start = park.copy()
    wall = 0.45 - w.radius - 0.00005
    for part in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.0):
        start[:, 0, :2] = park[:, 0, :2] + part * (z[:, :2] - park[:, 0, :2])
        u = (start[:, 0] - park[:, 0]) / (2 * (2 * DT) ** 3)
        link = np.repeat(np.array([u, -u, -u, u]), 2, axis=0)
        if np.max(abs(start[:, 0, 1])) <= wall and verified(w, rollout(park, link), link):
            break
    if np.max(abs(start[:, 0, 1])) > wall or not verified(w, rollout(park, link), link):
        jerk = np.empty((0, 6, 3))
        elapsed = prep + clock() - t
        rec.update(
            origin=None,
            skip=False,
            part=part,
            origin_ms=0.0,
            compute=elapsed,
            ticks=ceil(elapsed / DT),
            status="no_connector",
            rounds=0,
            control=sha256(jerk.tobytes()).hexdigest(),
        )
        return rec, dict(agents=[]), jerk, np.empty((0, 0, 2))
    controls, u, log = actors.team(start[:, 0, :2], dest, wall, arm, t + LIMIT - prep - 0.15)
    proof = log["agents"][0]["proof"] if log.get("agents") else None
    rec.update(origin=proof, part=part, skip=bool((proof or {}).get("um", 0)))
    jerk = np.empty((0, 6, 3))
    cp = np.empty((0, 0, 2))
    status = "no_agreement"
    if u is not None:
        v = np.concatenate([link, u])
        q = rollout(park, v)
        status = "verification_failed"
        if (
            verified(w, q, v)
            and np.max(abs(q[-1, :, 1:])) < 1e-7
            and np.max(abs(q[-1, :, 0, :2] - dest)) < 1e-6
        ):
            jerk = v
            cp = controls
            status = "dispatch"
    elapsed = prep + clock() - t
    ticks = ceil(elapsed / DT)
    if ticks * DT > LIMIT:
        jerk = np.empty((0, 6, 3))
        status = "timeout"
    rec.update(
        compute=elapsed,
        ticks=ticks,
        status=status,
        control=sha256(jerk.tobytes()).hexdigest(),
        rounds=sum(len(a["history"]) for a in log["agents"][0]["trials"]) if log.get("agents") else -1,
    )
    return rec, log, jerk, cp
