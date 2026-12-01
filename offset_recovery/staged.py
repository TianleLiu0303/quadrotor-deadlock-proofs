"""Retain the original recovery and search one additional parking move."""

from time import perf_counter

import numpy as np
from scipy.ndimage import label

from .geometry import path_coordinate


RECOVERY_BUDGET_S = 8.5
CONNECTION_RADIUS_M = .22
MAX_PARKING_POINTS = 8


def reachable_points(world, start, parked):
    """Use connected lattice regions to shortlist cells. A* still checks each route."""
    cells = world.free_nodes(parked)
    regions, _ = label(cells, np.ones((3, 3), dtype=int))
    points = world.nodes[cells]
    point_regions = regions[cells]
    separation = np.linalg.norm(points - start, axis=-1)
    order = np.argsort(separation, kind="stable")[:20]
    reachable = {point_regions[j] for j in order if separation[j] < CONNECTION_RADIUS_M
                 and world.segment_clear(start, points[j], parked)}
    return points[np.isin(point_regions, list(reachable))]


def parking_points(world, start, parked, through, goals):
    points = reachable_points(world, start, parked)
    if not len(points):
        return []
    travel = np.linalg.norm(points - start, axis=-1)
    through_gap = np.min([path_coordinate(points, route.waypoints)[0]
                          for route in through], axis=0)
    goal_gap = np.linalg.norm(points[:, None, :] - goals[None, :, :], axis=-1).min(axis=1)
    clear = (travel > .16) & (through_gap > world.separation + .025)
    clear &= goal_gap > world.separation + .02
    if not np.any(clear):
        return []
    # Prefer short clearance moves, then cover distinct parts of free space.
    points, travel, gap = points[clear], travel[clear], through_gap[clear]
    order = np.argsort(travel - .35 * np.minimum(gap, .60), kind="stable")
    choices = []
    for j in order:
        p = points[j]
        if all(np.linalg.norm(p - q) >= .24 for q in choices):
            choices.append(p)
            if len(choices) == MAX_PARKING_POINTS:
                break
    return choices


def certified_pair_at_rest(backend, world, stopped, goals, pair):
    fleet = [backend.Aircraft(i, world) for i in range(len(goals))]
    reports = backend.exchange(fleet, stopped, goals, 0)
    witnessed = [item for item in reports if item["proved"] and tuple(item["pair"]) == pair]
    if {item["observer"] for item in witnessed} == set(pair):
        return witnessed
    return []


def staged_recover(backend, original, diagnostics, world, measured, stopped, goals, pair,
                   field, nominal, backup_inputs, capped):
    """Search with the original motion planner and verification backend."""
    started = perf_counter()
    deadline = started + RECOVERY_BUDGET_S
    solution, audit = original(world, measured, stopped, goals, pair, field,
                               nominal, backup_inputs, capped)
    diagnostics.update(original_candidate_count=len(audit),
                       original_search_s=perf_counter() - started)
    if perf_counter() >= deadline:
        diagnostics["status"] = "budget_exhausted"
        return None, audit
    if solution is not None:
        diagnostics["status"] = "original_safe_seed"
        return solution, audit
    if capped:
        witnesses = certified_pair_at_rest(backend, world, stopped, goals, pair)
        if not witnesses:
            diagnostics["status"] = "no_witness_at_rest"
            return None, audit
        diagnostics["rest_certificate"] = witnesses

    positions = stopped[:, 0, :2]
    directions = [1 if field.at(g) > field.at(p) else -1
                  for p, g in zip(positions, goals, strict=True)]
    outsiders = [i for i in range(len(positions)) if i not in pair]
    if capped:
        reference = stopped
    else:
        reference = measured
    park_candidates = {}
    for i in outsiders:
        opposing = [nominal[j] for j in range(len(nominal)) if directions[j] != directions[i]]
        park_candidates[i] = parking_points(world, positions[i], np.delete(positions, i, axis=0),
                                            opposing, goals)

    def candidates():
        # Include a no-parking branch to isolate the effect of a wider refuge bank.
        yield None, None
        for index in range(MAX_PARKING_POINTS):
            for i in outsiders:
                if index < len(park_candidates[i]):
                    yield i, park_candidates[i][index]

    for parked_i, park in candidates():
        if perf_counter() >= deadline:
            break
        post = positions.copy()
        if parked_i is None:
            pre = []
        else:
            result = backend.plan_motion(world, positions[parked_i], park,
                                          np.delete(positions, parked_i, axis=0))
            if result is None:
                continue
            pre = [backend.Leg(parked_i, park, result[1])]
            post[parked_i] = park
        for i, j in (pair, pair[::-1]):
            reachable = reachable_points(world, post[i], np.delete(post, i, axis=0))
            points = [(kind, q) for kind, q in backend.yielding_options(
                world, post, i, j, nominal[i].anchors, nominal, False, field, directions[i])
                      if len(reachable) and np.linalg.norm(reachable - q, axis=-1).min() < .15]
            if len(reachable):
                # A wider, reachable map-driven bank covers refuge mouth and pocket.
                distance = np.linalg.norm(reachable - post[i], axis=-1)
                gap = path_coordinate(reachable, nominal[j].waypoints)[0]
                choices = np.flatnonzero((distance > .12) & (gap > world.separation + .008))
                rank = choices[np.argsort(distance[choices], kind="stable")]
                diverse = [p for _, p in points]
                added = 0
                for k in rank:
                    p = reachable[k]
                    if all(np.linalg.norm(p - q) >= .14 for q in diverse):
                        diverse.append(p)
                        points.append(("reachable free space", p))
                        added += 1
                        if added >= 10:
                            break
            for source, q in points:
                if perf_counter() >= deadline:
                    break
                row = dict(source=source, yielder=i, first=j, point_m=q.tolist())
                row["parking_aircraft"] = parked_i
                row["parking_point_m"] = None if park is None else park.tolist()
                audit.append(row)
                legs, status = backend.candidate_legs(world, post, goals, i, j, q)
                row['status'] = status
                if legs is None:
                    continue
                try:
                    inputs, times = backend.schedule(stopped, pre + legs)
                except RuntimeError:
                    row['status'] = 'reservation_conflict'
                    continue
                full = np.concatenate((backup_inputs, inputs))
                states = backend.rollout(measured, full)
                if not backend.bounds(world, states, full)["certified"]:
                    row['status'] = 'failed_continuous_replay'
                    continue
                # Refine the verified seed when the remaining budget permits it.
                seed = inputs
                seed_ready = perf_counter()
                if seed_ready >= deadline:
                    break
                improved = 0
                if deadline - seed_ready > 1.0:
                    fitted, smoothed = backend.smooth_schedule(world, stopped, seed, times)
                    if perf_counter() < deadline:
                        trial = np.concatenate((backup_inputs, fitted))
                        actual = backend.rollout(measured, trial)
                        if backend.bounds(world, actual, trial)["certified"]:
                            inputs, states, improved = fitted, actual, smoothed
                if perf_counter() >= deadline:
                    diagnostics["status"] = "budget_exhausted"
                    return None, audit
                post_proof = states[len(backup_inputs):] if capped else states
                excursion = backend.sampled_retreat(field, post_proof, reference, directions)
                retreat_enclosure = backend.outward_bound(field, post_proof, reference, directions)
                length = backend.arc_lengths(states[len(backup_inputs):], inputs,
                                              backend.DT, 8).sum(axis=0)
                row.update(status="certified", schedule=times, optimized_legs=improved,
                           post_request_outward_sampled_m=excursion,
                           post_request_outward_upper_m=retreat_enclosure, length_m=length.tolist(),
                           duration_s=len(inputs) * backend.DT)
                diagnostics.update(status="expanded_safe_seed", seed_ready_s=seed_ready - started,
                                   parking_aircraft=None if parked_i is None else parked_i + 1,
                                   additional_candidate_count=len(audit) - diagnostics["original_candidate_count"])
                return (inputs, row, 1, []), audit
    diagnostics.update(status="budget_exhausted" if perf_counter() >= deadline else "no_candidate",
                       additional_candidate_count=len(audit) - diagnostics["original_candidate_count"])
    return None, audit


def install(backend, diagnostics):
    """Use the original fast motion generator in both branches, including refinement."""
    archived = backend.recover

    def recover(*args):
        return staged_recover(backend, archived, diagnostics, *args)

    backend.recover = recover
