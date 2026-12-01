"""Continuous packing certificates constructed from a local flight snapshot."""

from itertools import combinations, product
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


def free_sections(world, axis, coordinate, *, margin=0., axial_margin=0.):
    """Free transverse intervals at a plane. Axial inflation is optional."""
    normal = 1 - axis
    radius = world.radius + margin
    lower, upper = world.lower[normal] + radius, world.upper[normal] - radius
    intervals = []
    walls = world.walls[(world.walls[:, 0, axis] - axial_margin <= coordinate)
                        & (coordinate <= world.walls[:, 1, axis] + axial_margin)]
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


def section_cover(world, axis, lo, hi):
    """Outer cover valid on an entire closed axial interval, including corners."""
    faces = world.walls[:, :, axis].ravel()
    ends = np.unique(np.r_[lo, faces[(lo < faces) & (faces < hi)], hi])
    planes = np.r_[ends, .5 * (ends[:-1] + ends[1:])]
    spans = [span for plane in planes for span in free_sections(world, axis, plane)]
    if not spans:
        return None
    return float(min(a for a, _ in spans) - GEOMETRY_EPS), float(max(b for _, b in spans) + GEOMETRY_EPS)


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
    world, positions, goals, neighbors, observer, goal_radius, *, retreat_budget=0.0
):
    """Rule out a first forward advance while four aircraft respect the retreat cap.

    The lower and upper bounds concern all positions in the region, independent
    of velocities, allowed inputs, and the motion of other aircraft.
    """
    positions, goals, neighbors = _snapshot(positions, goals, neighbors, observer, goal_radius, retreat_budget)
    if len(neighbors) < 4:
        return []
    separation = world.separation
    proofs = []
    for axis in range(2):
        normal = 1 - axis
        x, y = positions[:, axis], positions[:, normal]
        advance = goals[:, axis] - x
        positive = [i for i in neighbors if advance[i] > goal_radius]
        negative = [i for i in neighbors if advance[i] < -goal_radius]
        for forward, backward in product(combinations(positive, 2), combinations(negative, 2)):
            members = (*forward, *backward)
            if observer not in members:
                continue
            a, b = np.array(sorted(forward, key=lambda i: y[i])), np.array(sorted(backward, key=lambda i: y[i]))
            if y[a[0]] >= y[a[1]] or y[b[0]] >= y[b[1]]:
                continue
            gaps = x[b] - x[a]
            minimum_gap = min(x[b]) - max(x[a])
            if minimum_gap <= 0. or max(gaps) > separation + retreat_budget:
                continue
            signs = np.array([1., 1., -1., -1.])
            ordered = np.r_[a, b]
            best = None
            for step in separation * np.arange(.25, .56, .025):
                if 2 * step >= minimum_gap or min(abs(advance[ordered])) <= step + goal_radius:
                    break
                axial_span = max(abs(x[a[0]] - x[a[1]]), abs(x[b[0]] - x[b[1]])) + step + retreat_budget
                if axial_span >= separation:
                    break
                bounds = x[ordered, None] + signs[:, None] * np.array([-retreat_budget, step])
                domain = [float(bounds.min()), float(bounds.max())]
                cover = section_cover(world, axis, *domain)
                if cover is None:
                    continue
                width = cover[1] - cover[0]
                vertical = np.sqrt(separation**2 - axial_span**2)
                cross = width - vertical
                along = float(max(gaps) + retreat_budget - step)
                upper = np.hypot(along, cross) + GEOMETRY_EPS
                if cross < 0. or upper >= separation - GEOMETRY_EPS:
                    continue
                if best is None or upper < best["boundary_pair_max_m"]:
                    blockers = [int(i) for i in ordered]
                    best = dict(kind="packing", aircraft=blockers, observer=observer, proved=True,
                                axis=axis, signs=signs.tolist(), pairs=np.stack((a, b), axis=-1).tolist(),
                                groups=[a.tolist(), b.tolist()], axial_domain_m=domain,
                                bands_m=np.sort(bounds, axis=1).tolist(), transverse_m=list(cover),
                                center_width_m=float(width), pair_separation_m=separation,
                                min_side_spacing_m=float(vertical), first_advance_bound_m=float(step),
                                boundary_pair_max_m=float(upper), max_rank_pair_axial_m=along,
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
