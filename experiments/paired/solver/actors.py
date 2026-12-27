"""Six private processes. Every link is a synchronous bidirectional IPC channel."""

import os
from time import perf_counter
import numpy as np
from .peer import H, build, digest, local_vote, parameters, step
import multiprocessing as mp
from multiprocessing.connection import wait
import traceback
import time
from . import reserve, horizon, tight, caps, forward, rprior

RTT = []


def latency(tag):
    global rf, rc
    if is_forward:
        idx = 2 + rf % 22
        rf += 1
    else:
        idx = 24 + rc % 130
        rc += 1
    delay = RTT[idx]
    receipts.append([tag, idx, delay])
    time.sleep(delay / 1e6)


def vote(i, links, epoch, tag, packet):
    for pipe in links.values():
        pipe.send((epoch, tag, packet))
    result = {i: packet}
    for k, pipe in links.items():
        a, b, x = pipe.recv()
        assert a == epoch and b == tag
        result[k] = x
    latency(tag)
    return [result[k] for k in sorted(result)]


def agent(i, links, start, goal, wall, arm, end, sink):
    global receipts, is_forward, rf, rc
    receipts = []
    is_forward = False
    rf = rc = 0
    try:
        sgn = int(np.sign(goal[0] - start[0]))
        packets = vote(i, links, -1, "state", (start, sgn, goal))
        poses = {j: (p, s) for j, (p, s, g) in enumerate(packets)}
        proof = None
        t0 = perf_counter()
        if arm in ("prune", "bound"):
            proof = reserve.proof([p for p, s, g in packets], [g for p, s, g in packets])
        trials = []
        configs, guide = caps.schedule(poses, arm, (proof or {}).get("um", 0))
        rank, origin = parameters(i, poses)
        check_ms = 1000 * (perf_counter() - t0)
        mirror0 = horizon.timing(packets, origin, None, "gap_max")["mirror"]
        chosen = None
        for h, cfg in enumerate(configs):
            kind = cfg["kind"]
            n0 = cfg["n"]
            count = cfg["count"]
            mono = kind == "F"
            is_forward = False  # identical replay index sequence across arms
            mirror = not mirror0 if kind == "mirror" else mirror0
            mode = n0 * 10 + int(not mono)
            if mono:
                cp = forward.seed(i, packets, n0)
            elif kind == "cap":
                cp = tight.seed(i, packets, origin, cfg["um"] * 1.0e-6, n0)
            elif kind == "free":
                cp = rprior.seed(i, packets, origin)
            else:
                cp = horizon.seed(start, goal, rank, sgn, origin, n0, mirror)
            assert len(cp) == n0 + 3
            m = build(start, goal, n0, sgn, mono, wall, cp, 0)
            if cfg["um"] is not None:
                # Tighten -sign*x control point rows. This suffices on the continuous spline.
                cap = cfg["um"] * 1.0e-6 - sgn * start[0]
                m["b"][1][:] = cap
                m["guardb"][: len(cp)] = cap
            record = dict(
                mode=mode,
                monotone=mono,
                mirror=mirror,
                local_variables=len(m["linear"]),
                segments=n0,
                proposal=cfg,
                history=[],
                initial=digest(cp),
            )
            trials.append(record)
            remote = vote(i, links, h, "initial", cp)
            best = None
            for n in range(count):
                before = cp
                cp, slack, solve_s = step(m, before, remote[:i] + remote[i + 1 :])
                remote = vote(i, links, (h, n), "curve", cp)
                ok, minimum = local_vote(m, cp, remote[:i] + remote[i + 1 :])
                d = digest(np.asarray(remote))
                length = np.linalg.norm(np.diff((m["hull"] @ cp)[:, 0, :], axis=0), axis=1).sum()
                # Maximal Bernstein support and matching sum of local merits.
                E = float(np.max(sgn * (start[0] - (m["hull"] @ cp)[:, :, 0])))
                poly = float(np.linalg.norm(np.diff(cp, axis=0), axis=1).sum())
                J = poly + 60 * E + 1.5e-6 * np.sum(np.diff(cp, n=3, axis=0) ** 2) / H**5
                expiry = perf_counter() + 0.22 > end
                peers = vote(
                    i, links, (h, n), "vote", (ok, d, float(length), expiry, float(slack), E, float(J))
                )
                assert all(a[1] == d for a in peers)
                agreed = all(a[0] for a in peers)
                stop = any(a[3] for a in peers)
                record["history"].append(
                    [
                        n,
                        d,
                        bool(ok),
                        float(slack),
                        minimum,
                        float(solve_s),
                        float(np.linalg.norm(cp - before)),
                        float(length),
                        bool(stop),
                        E,
                        float(J),
                    ]
                )
                if agreed:
                    score = (max(a[5] for a in peers), sum(a[6] for a in peers))
                    if best is None or best[0] > score:
                        best = (score, cp.copy(), n, d)
                    if n >= 3:
                        break

                if stop:
                    break
            if best is not None:
                _, controls, k, token = best
                selected = vote(i, links, h, "commit", (k, token))
                assert all(v == (k, token) for v in selected)
                u = np.diff(controls, n=3, axis=0) / H**3
                jerk = np.repeat(u, 4, axis=0)
                chosen = dict(epoch=[h, k], digest=token, mode=mode, monotone=mono, mirror=mirror)
                break
            if stop:
                break
        sink.send(
            (
                i,
                dict(
                    guide=guide,
                    proof=proof,
                    check_ms=check_ms,
                    timing=receipts,
                    rank=rank,
                    pid=os.getpid(),
                    trials=trials,
                    chosen=chosen,
                ),
                None if not chosen else controls,
                None if not chosen else jerk,
            )
        )
    except BaseException:
        sink.send((i, traceback.format_exc(), None, None))


def team(start, goals, wall, arm, end):
    # Coordinator relays no iterates. It only creates the channels and collects the committed first plan.
    ctx = mp.get_context("fork")
    links = [{} for _ in range(6)]
    for i in range(6):
        for j in range(i):
            links[i][j], links[j][i] = ctx.Pipe()
    jobs = []
    results = {}
    readers = []
    for i in range(6):
        reader, sink = ctx.Pipe(False)
        job = ctx.Process(
            target=agent, args=(i, links[i], start[i].copy(), goals[i].copy(), wall, arm, end, sink)
        )
        job.start()
        jobs.append(job)
        readers.append(reader)
    try:
        while readers:
            ready = wait(readers, timeout=max(0.0, end - perf_counter()))
            if not ready:
                return None, None, dict(timeout=True)
            for pipe in ready:
                i, r, ctrl, j = pipe.recv()
                if isinstance(r, str):
                    raise RuntimeError(r)
                readers.remove(pipe)
                results[i] = (r, ctrl, j)
        info = [results[k][0] for k in range(6)]
        assert all(x["proof"] == info[0]["proof"] for x in info)
        assert len(set(a["pid"] for a in info)) == 6
        assert all(x["chosen"] == info[0]["chosen"] for x in info)
        if not info[0]["chosen"]:
            return None, None, dict(agents=info)
        cp = np.array([results[i][1] for i in range(6)])
        assert digest(cp) == info[0]["chosen"]["digest"]
        ctrl = np.pad(np.stack([results[i][2] for i in range(6)], axis=1), ((0, 0), (0, 0), (0, 1)))
        return cp, ctrl, dict(agents=info)
    finally:
        for job in jobs:
            job.join(timeout=0.01)
            if job.is_alive():
                job.terminate()
                job.join()
