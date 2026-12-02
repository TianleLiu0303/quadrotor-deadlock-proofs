"""Common, deadline-limited bounded-jerk recovery for opposing rows.

The search enumerates a yielding row, a boundary rank, and an axial
berth from the measured safe stopped snapshot. A vacant lane advances
the opposing rank and is then filled by the next blocking rank. Motion
between these configurations uses synchronized rest-to-rest jerk
profiles, followed by a joint continuous-time check.
"""

from dataclasses import asdict
from time import perf_counter

import numpy as np

from certificates.motion import certify_constant_jerk
from offset_recovery.dynamics import DT, FLIGHT_LIMITS, rollout, s_curve_controls


def _edge_is_clear(start, end, pair, distance, center_lo, center_hi):
    """Exact affine-path clearance before a common time reparametrization."""
    if np.any(end[:, :2] < center_lo) or np.any(end[:, :2] > center_hi):
        return False
    i, j = pair
    offset = start[i] - start[j]
    increment = end[i] - end[j] - offset
    magnitude = np.einsum("ij,ij->i", increment, increment)
    dot = np.einsum("ij,ij->i", offset, increment)
    mu = np.divide(-dot, magnitude, out=np.zeros_like(dot), where=magnitude > 0)
    nearest = offset + np.clip(mu, 0., 1.)[:, None] * increment
    return float(np.min(np.einsum("ij,ij->i", nearest, nearest))) >= (distance + 5e-8)**2


def _lanes(count, lower_y, upper_y, required):
    free = upper_y - lower_y - (count - 1) * required
    if free <= 1e-7:
        return None
    spacing = required + min(.02 * required, free / (count + 1))
    return (lower_y + upper_y) / 2 + spacing * (np.arange(count) - (count - 1) / 2)


def _uniform_lanes(start, target, groups, center_lo, center_hi, distance):
    """A forward-only alternative when all conflict rows fit on separate lanes."""
    y = _lanes(len(start), center_lo[1], center_hi[1], distance)
    if y is None:
        return None
    staging = start.copy()
    destination = target.copy()
    # Give each row a contiguous ordered block of lanes. Try both stackings.
    for rank_rows in (groups, groups[::-1]):
        order = np.concatenate(rank_rows)
        staging[order, 1] = y
        destination[order, 1] = y
        yield [start, staging.copy(), destination.copy(), target]


def _vacancy_plan(start, goals, yielding, crossing, lane, berth_x):
    """Propagate a free lane across the blocked row and restore both goal orders."""
    positions = start.copy()
    phases = [positions.copy()]
    owner = yielding[0]

    def save():
        if np.max(np.abs(positions - phases[-1])) > 1e-12:
            phases.append(positions.copy())

    positions[yielding, 1] = lane
    positions[crossing, 1] = lane
    save()
    positions[owner, 0] = berth_x
    save()
    positions[owner, 1] = lane[-1]
    save()
    for rank in range(len(yielding)):
        if rank:
            positions[yielding[rank], 1] = lane[rank - 1]
        if rank == len(yielding) - 1:
            positions[owner, 1] = lane[0]
        save()
        positions[crossing[rank], 0] = goals[crossing[rank], 0]
        save()
    positions[crossing, 1] = goals[crossing, 1]
    positions[yielding[1:], 0] = goals[yielding[1:], 0]
    save()
    positions[yielding[1:], 1] = goals[yielding[1:], 1]
    save()
    positions[owner] = goals[owner]
    save()
    return phases


def _merge_phases(phases, clear):
    """Execute nearby independent phases together when their joint sweep is clear."""
    planned = [phases[0]]
    index = 0
    while index < len(phases) - 1:
        last = min(len(phases) - 1, index + 3)
        while last > index + 1 and not clear(phases[index], phases[last]):
            last -= 1
        planned.append(phases[last])
        index = last
    return planned


def _commands(phases, limits):
    controls = []
    for start, end in zip(phases, phases[1:]):
        delta = end - start
        maximum = float(np.linalg.norm(delta, axis=1).max())
        if maximum <= 1e-12:
            continue
        # A common scalar profile keeps all pair paths affine in progress.
        envelope = s_curve_controls(np.array([maximum, 0., 0.]), limits)[:, 0]
        controls.append(envelope[:, None, None] * (delta / maximum)[None, :, :])
    dims = phases[0].shape
    return np.concatenate(controls) if controls else np.zeros((1, *dims))


def recover(stopped, goals, world, *, budget_s=8.5, deadline=None):
    """Return verified jerk commands and diagnostics, or ``None`` and a reason.

    All detector arms call this function with the same maps, budgets, and
    optimizer. The stopped state is ``(N,3,D)`` with D=2 or 3. The world
    supplies planar physical bounds, wall clearance radius, and pair
    separation. An optional positive ``world.speed`` caps plant speed.
    """
    began = perf_counter()
    deadline = min(began + budget_s, deadline) if deadline is not None else began + budget_s
    stopped = np.asarray(stopped, dtype=float)
    goals = np.asarray(goals, dtype=float)
    if stopped.ndim != 3 or stopped.shape[1] != 3 or stopped.shape[2] not in (2, 3):
        raise ValueError("stopped must have shape (N,3,D) with D equal to 2 or 3")
    if stopped.shape[0] < 2 or goals.ndim != 2 or goals.shape[0] != stopped.shape[0] or goals.shape[1] not in (2, 3):
        raise ValueError("provide planar goals for every aircraft")
    if not np.isfinite(stopped).all() or not np.isfinite(goals).all():
        raise ValueError("states and goals must be finite")
    if np.max(np.abs(stopped[:, 1:])) > 1e-8:
        return None, {"status": "not_at_rest", "wall_s": perf_counter() - began}

    start = stopped[:, 0].copy()
    target = start.copy()
    target[:, :2] = goals[:, :2]
    if start.shape[1] == 3 and goals.shape[1] == 3:
        if np.max(np.abs(goals[:, 2] - start[:, 2])) > 1e-8:
            raise ValueError("recovery holds altitude fixed")
    directions = np.sign(target[:, 0] - start[:, 0])
    lower, upper = np.asarray(world.lower), np.asarray(world.upper)
    wall = float(world.radius)
    distance = float(world.separation)
    limits = (min(float(getattr(world, "speed", FLIGHT_LIMITS[0])), FLIGHT_LIMITS[0]),
              *FLIGHT_LIMITS[1:])
    center_lo, center_hi = lower + wall, upper - wall
    pairs = np.triu_indices(len(start), 1)
    groups = tuple(np.flatnonzero(directions == sign) for sign in (1, -1))
    groups = tuple(group[np.argsort(start[group, 1], kind="stable")] for group in groups)
    if np.any(start[:, :2] < center_lo) or np.any(start[:, :2] > center_hi):
        return None, {"status": "invalid_workspace", "wall_s": perf_counter() - began}

    def clear(a, b):
        return _edge_is_clear(a, b, pairs, distance, center_lo, center_hi)

    def candidates():
        yield [start, target], {"mode": "direct"}
        stacked = _uniform_lanes(start, target, groups, center_lo, center_hi, distance)
        if not np.any(directions == 0) and stacked is not None:
            for plan in stacked:
                yield plan, {"mode": "separate_lanes"}
        if len(groups[0]) != len(groups[1]) or not len(groups[0]) or np.any(directions == 0):
            return
        lane = _lanes(len(groups[0]), center_lo[1], center_hi[1], distance)
        if lane is None:
            return
        clearance = 1.02 * distance
        for side, direction in enumerate((1, -1)):
            yielding, crossing = groups[side], groups[1 - side]
            origin = direction * start[yielding, 0]
            destination = direction * target[crossing, 0]
            axis_limits = np.sort(direction * np.array([center_lo[0], center_hi[0]]))
            left = max(float(axis_limits[0]), float(destination.max() + clearance))
            right = min(float(axis_limits[1]), float(origin.min() - clearance))
            if left > right:
                continue
            # The closest feasible berth is preferred when other scores tie.
            for berth in dict.fromkeys((right, (left + right) / 2, left)):
                for orientation in (1, -1):
                    ranked = yielding[::orientation]
                    plan = _vacancy_plan(start, target, ranked, crossing[::orientation],
                                         lane[::orientation], direction * berth)
                    yield plan, {"mode": "one_berth", "retreater": int(ranked[0]),
                                 "berth_x_m": float(direction * berth), "orientation": orientation}

    winner = None
    assessed = accepted = 0
    for phases, label in candidates():
        if perf_counter() >= deadline:
            break
        assessed += 1
        if not all(clear(a, b) for a, b in zip(phases, phases[1:])):
            continue
        phases = _merge_phases(phases, clear)
        commands = _commands(phases, limits)
        states = rollout(stopped, commands)
        verified = certify_constant_jerk(
            states, commands, DT, workspace_lower=lower, workspace_upper=upper,
            obstacles=getattr(world, "walls", ()), wall_clearance=wall, pair_clearance=distance,
            speed_limit=limits[0], acceleration_limit=limits[1], jerk_limit=limits[2],
        )
        if perf_counter() >= deadline:
            break
        if not verified.certified or not np.allclose(states[-1, :, 0], target, atol=1e-7, rtol=0):
            continue
        if np.max(np.abs(states[-1, :, 1:])) > 1e-7:
            continue
        progress = (states[:, :, 0, 0] - start[None, :, 0]) * directions[None, :]
        retreat = np.maximum(-progress.min(axis=0), 0.)
        length = float(np.linalg.norm(np.diff(phases, axis=0), axis=2).sum())
        score = (int(np.count_nonzero(retreat > 1e-6)), len(commands), length, float(retreat.max()))
        accepted += 1
        if winner is None or score < winner[0]:
            details = dict(label, **asdict(verified), retreat_m=retreat.tolist(),
                           duration_s=len(commands) * DT, length_m=length,
                           recovery_phases=len(phases) - 1)
            winner = score, commands, details

    elapsed = perf_counter() - began
    diagnostics = {"wall_s": elapsed, "assessed": assessed, "accepted": accepted}
    if winner is None:
        return None, dict(diagnostics, status="budget_exhausted" if perf_counter() >= deadline else "no_verified_plan")
    return winner[1], dict(diagnostics, **winner[2], status="verified")
