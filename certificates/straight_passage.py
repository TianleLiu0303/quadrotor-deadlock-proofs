"""Continuous packing certificates constructed from a local flight snapshot."""

from itertools import combinations, product
from math import hypot, sqrt
from numbers import Integral

import numpy as np

GEOMETRY_EPS = 1e-8


def _snapshot(positions, goals, neighbors, observer, goal_radius, retreat_budget):
    positions = np.asarray(positions, dtype=float)
    goals = np.asarray(goals, dtype=float)
    if positions.ndim != 2 or positions.shape[1] != 2 or goals.shape != positions.shape:
        raise ValueError("positions and goals must be arrays of shape (aircraft, 2)")
    if not np.isfinite(positions).all() or not np.isfinite(goals).all():
        raise ValueError("positions and goals must be finite")
    neighbors = tuple(neighbors)
    if any(not isinstance(i, Integral) or not 0 <= i < len(positions) for i in (*neighbors, observer)):
        raise ValueError("neighbor and observer indices must refer to the snapshot")
    if len(set(neighbors)) != len(neighbors):
        raise ValueError("neighbor indices must be unique")
    if not np.isfinite([goal_radius, retreat_budget]).all() or min(goal_radius, retreat_budget) < 0:
        raise ValueError("goal radius and retreat budget must be finite and nonnegative")
    return positions, goals, neighbors


def _free_intervals(world, normal, walls, radius):
    lower, upper = world.lower[normal] + radius, world.upper[normal] - radius
    intervals = []
    for lo, hi in sorted(walls[:, :, normal].tolist()):
        left, right = lo - radius, hi + radius
        if right <= lower or left >= upper:
            continue
        if left >= lower:
            intervals.append((lower, left))
        lower = max(lower, right)
    if lower <= upper:
        intervals.append((lower, upper))
    return intervals


def free_sections(world, axis, coordinate, *, margin=0., axial_margin=0.):
    """Free transverse intervals at a plane. Axial inflation is optional."""
    walls = world.walls[(world.walls[:, 0, axis] - axial_margin <= coordinate)
                        & (coordinate <= world.walls[:, 1, axis] + axial_margin)]
    return _free_intervals(world, 1 - axis, walls, world.radius + margin)


def section_cover(world, axis, lo, hi, *, slack=GEOMETRY_EPS):
    """Outer cover valid on an entire closed axial interval, including corners."""
    walls = world.walls
    radius = world.radius - slack
    faces = walls[:, :, axis].ravel()
    ends = np.unique(np.r_[lo, faces[(lo < faces) & (faces < hi)], hi])
    spans = [span for face in ends for span in free_sections(world, axis, face, margin=-slack)]
    # Between consecutive wall faces, select walls active in the open interval
    # directly. A midpoint can round to a face in a very short interval.
    for left, right in zip(ends[:-1], ends[1:]):
        active = (walls[:, 0, axis] <= left) & (right <= walls[:, 1, axis])
        spans.extend(_free_intervals(world, 1 - axis, walls[active], radius))
    if not spans:
        return None
    return float(min(a for a, _ in spans) - slack), float(max(b for _, b in spans) + slack)


def linear_exchange_proofs(
    world, positions, goals, neighbors, observer, goal_radius, *, retreat_budget=0.0
):
    """Yield exchanges that require retreat from a safe planar snapshot."""
    positions, goals, neighbors = _snapshot(positions, goals, neighbors, observer, goal_radius, retreat_budget)
    for axis in range(2):
        x, g = positions[:, axis], goals[:, axis]
        advance = g-x
        forward = [i for i in neighbors if advance[i]>goal_radius]
        backward = [i for i in neighbors if advance[i]<-goal_radius]
        for i,j in product(forward,backward):
            if observer not in (i,j) or not x[i]<x[j] or g[i]-g[j]<=2*goal_radius+GEOMETRY_EPS:
                continue
            domain = [float(x[i]-retreat_budget),float(x[j]+retreat_budget)]
            transverse = section_cover(world,axis,*domain)
            if transverse is None:
                continue
            width = transverse[1]-transverse[0]
            if width<world.separation-GEOMETRY_EPS:
                yield dict(kind="linear_exchange",axis=axis,aircraft=[i,j],pairs=[[i,j]],signs=[1.,-1.],
                           observer=observer,proved=True,axial_domain_m=domain,transverse_m=list(transverse),
                           center_width_m=width,pair_separation_m=world.separation,retreat_budget_m=retreat_budget)


def packing_proofs(
    world, positions, goals, neighbors, observer, goal_radius, *, retreat_budget=0.0,
    group_size=2, trial_steps=None,
):
    """Apply Theorem 2 to two opposing groups of ``group_size`` aircraft.

    The caller provides a safe snapshot and an axis-aligned obstacle map.
    ``trial_steps``, if given, is a collection of positive distances in metres.
    The default uses the same distances relative to separation as the four-aircraft
    detector. A missing witness leaves reachability undecided.
    """
    positions, goals, neighbors = _snapshot(positions, goals, neighbors, observer, goal_radius, retreat_budget)
    if not isinstance(group_size, Integral) or group_size < 2:
        raise ValueError("group_size must be an integer of at least two")
    if len(neighbors) < 2 * group_size or observer not in neighbors:
        return []
    separation = float(world.separation)
    if not np.isfinite(separation) or separation <= 0:
        raise ValueError("the required separation must be finite and positive")
    if trial_steps is None:
        trial_steps = separation * np.arange(.25, .56, .025)
    else:
        trial_steps = np.asarray(tuple(trial_steps), dtype=float)
        if trial_steps.ndim != 1 or not np.isfinite(trial_steps).all() or np.any(trial_steps <= 0):
            raise ValueError("trial steps must be finite positive distances")
        trial_steps = np.unique(trial_steps)

    # The absolute padding covers the paper's SI scales. Increase it when
    # map coordinates have larger floating-point spacing.
    scale = max(np.abs(positions).max(), np.abs(goals).max(), np.abs(world.lower).max(),
                np.abs(world.upper).max(), np.abs(world.walls).max(initial=0),
                separation, retreat_budget, goal_radius)
    slack = max(GEOMETRY_EPS, 64 * np.finfo(float).eps * scale)
    separation_lower = separation - slack
    signs = np.r_[np.ones(group_size), -np.ones(group_size)]
    neighbors = sorted(neighbors)
    proofs = []
    for axis in range(2):
        normal = 1 - axis
        x, y = positions[:, axis], positions[:, normal]
        advance = goals[:, axis] - x
        positive = [i for i in neighbors if advance[i] > goal_radius]
        negative = [i for i in neighbors if advance[i] < -goal_radius]
        for forward, backward in product(combinations(positive, group_size),
                                         combinations(negative, group_size)):
            members = (*forward, *backward)
            if observer not in members:
                continue
            a, b = np.array(sorted(forward, key=lambda i: y[i])), np.array(sorted(backward, key=lambda i: y[i]))
            if np.any(np.diff(y[a]) <= 0) or np.any(np.diff(y[b]) <= 0):
                continue
            gaps = x[b] - x[a]
            g_lower = float(gaps.min()) - slack
            g_upper = float(gaps.max()) + slack
            spread = max(np.ptp(x[a]), np.ptp(x[b])) + slack
            ordered = np.r_[a, b]
            goal_advance = float(np.min(signs * advance[ordered])) - goal_radius - slack
            best = None
            for step in trial_steps:
                # The rank-matched gaps enter the theorem at the first advance.
                # G <= d + delta is not a hypothesis of that theorem.
                if 2 * step > g_lower or step >= goal_advance:
                    break
                axial_span = float(spread + step + retreat_budget)
                if axial_span >= separation_lower:
                    break
                along = float(g_upper + retreat_budget - step + slack)
                if along >= separation_lower:
                    continue
                bounds = x[ordered, None] + signs[:, None] * np.array([-retreat_budget, step])
                domain = [float(bounds.min()) - slack, float(bounds.max()) + slack]
                cover = section_cover(world, axis, *domain, slack=slack)
                if cover is None:
                    continue
                width = cover[1] - cover[0] + slack
                vertical = sqrt((separation_lower - axial_span) * (separation_lower + axial_span)) - slack
                cross = width - (group_size - 1) * vertical + slack
                if vertical <= 0 or cross < 0:
                    continue
                upper = hypot(along, cross) + slack
                if upper >= separation_lower:
                    continue
                if best is None or upper < best["boundary_pair_max_m"]:
                    blockers = [int(i) for i in ordered]
                    best = dict(kind="packing", group_size=int(group_size), aircraft=blockers,
                                observer=observer, proved=True,
                                axis=axis, signs=signs.tolist(), pairs=np.stack((a, b), axis=-1).tolist(),
                                groups=[a.tolist(), b.tolist()], axial_domain_m=domain,
                                bands_m=np.sort(bounds, axis=1).tolist(), transverse_m=list(cover),
                                center_width_m=float(width), pair_separation_m=separation,
                                min_initial_rank_gap_lower_m=g_lower, max_initial_rank_gap_upper_m=g_upper,
                                same_direction_axial_span_upper_m=axial_span,
                                min_side_spacing_m=float(vertical), first_advance_bound_m=float(step),
                                boundary_pair_max_m=float(upper), max_rank_pair_axial_m=along,
                                max_rank_pair_transverse_m=cross,
                                initial_progress_m=x[ordered].tolist(), retreat_budget_m=retreat_budget)
            if best:
                proofs.append(best)
    return proofs


def minimum_hitting_set(witnesses, aircraft_count):
    """Return a minimum set of aircraft meeting all certified groups.

    The witnesses must share the same retreat reference and cap. The
    exhaustive search is intended for small local groups. An empty list
    of witnesses returns None.
    """
    witnesses = [set(group) for group in witnesses]
    if not witnesses:
        return None
    if any(not group or any(not isinstance(i, Integral) or not 0 <= i < aircraft_count for i in group)
           for group in witnesses):
        raise ValueError("each witness must contain valid aircraft indices")
    for size in range(1, aircraft_count + 1):
        for members in combinations(range(aircraft_count), size):
            if all(group.intersection(members) for group in witnesses):
                return members
