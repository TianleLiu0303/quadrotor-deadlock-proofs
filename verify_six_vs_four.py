"""Check the six-aircraft certificate, recovery, and four-aircraft paths.

Normalized distance d is one. All checks use rational arithmetic. Each
phase linearly interpolates its endpoint configurations with a shared scalar
progress. A rest-to-rest quintic time law traverses the same configurations.
"""

import itertools
import json
from fractions import Fraction as Q


WIDTH = Q(21, 10)
LANES = (Q(3, 100), Q(21, 20), Q(207, 100))
STARTS = (Q(0), Q(11, 10))
GOALS = (Q(18, 5), Q(-5, 2))
STAGING = (Q(23, 10), Q(-6, 5))


def four_path(agents):
    """Return endpoint configurations for the six phases of the path."""
    rows = [[i for i, agent in enumerate(agents) if agent[0] == c] for c in range(2)]
    states = [[(STARTS[c], LANES[r]) for c, r in agents]]

    assigned = [0] * len(agents)
    for c, indices in enumerate(rows):
        lower_rank = 0 if c == 0 else len(LANES) - len(indices)
        for rank, i in enumerate(indices):
            assigned[i] = lower_rank + rank
    states.append([(STARTS[c], LANES[assigned[i]]) for i, (c, _) in enumerate(agents)])

    shared_lanes = set(assigned[i] for i in rows[0]) & set(assigned[i] for i in rows[1])
    assert len(shared_lanes) == 1
    waiting = [assigned[i] in shared_lanes for i in range(len(agents))]
    states.append([
        (STARTS[c] if waiting[i] else GOALS[c], y)
        for i, ((c, _), (_, y)) in enumerate(zip(agents, states[-1]))
    ])
    states.append([
        (x, LANES[2 * c] if waiting[i] else y)
        for i, ((c, _), (x, y)) in enumerate(zip(agents, states[-1]))
    ])
    states.append([
        (STAGING[c] if waiting[i] else GOALS[c], y)
        for i, ((c, _), (_, y)) in enumerate(zip(agents, states[-1]))
    ])
    states.append([(x, LANES[r]) for (_, r), (x, _) in zip(agents, states[-1])])
    states.append([(GOALS[c], LANES[r]) for c, r in agents])
    return states


def six_path(agents):
    """A full recovery in which only reverse rank zero retreats."""
    states = [[(STARTS[c], LANES[r]) for c, r in agents]]
    retreat_x = Q(9, 4)

    def move(*changes):
        following = states[-1].copy()
        for c, r, x, lane in changes:
            i = agents.index((c, r))
            following[i] = (x, LANES[lane])
        states.append(following)

    move((1, 0, retreat_x, 0))
    move((1, 0, retreat_x, 2))
    move((0, 0, GOALS[0], 0))
    move((1, 1, STARTS[1], 0))
    move((0, 1, GOALS[0], 1))
    move((1, 2, STARTS[1], 1), (1, 0, retreat_x, 0))
    move((0, 2, GOALS[0], 2))
    move((1, 1, GOALS[1], 0), (1, 2, GOALS[1], 1))
    move((1, 1, GOALS[1], 1), (1, 2, GOALS[1], 2))
    move((1, 0, GOALS[1], 0))
    return states


def squared_gap_at_closest_approach(a0, a1, b0, b1):
    offset = tuple(x - y for x, y in zip(a0, b0))
    final = tuple(x - y for x, y in zip(a1, b1))
    increment = tuple(x - y for x, y in zip(final, offset))
    increment_sq = sum(d * d for d in increment)
    mu = -sum(x * d for x, d in zip(offset, increment)) / increment_sq if increment_sq else Q(0)
    mu = min(Q(1), max(Q(0), mu))
    return sum((x + mu * d) ** 2 for x, d in zip(offset, increment))


def verify_path(agents, path, retreater=None):
    assert path[0] == [(STARTS[c], LANES[r]) for c, r in agents]
    assert path[-1] == [(GOALS[c], LANES[r]) for c, r in agents]
    assert all(0 < y < WIDTH for phase in path for _, y in phase)
    minimum = None
    for a, b in zip(path[:-1], path[1:]):
        for (c, r), (x0, _), (x1, _) in zip(agents, a, b):
            if (c, r) != retreater:
                assert (1 if c == 0 else -1) * (x1 - x0) >= 0
        for i, j in itertools.combinations(range(len(agents)), 2):
            gap_sq = squared_gap_at_closest_approach(a[i], b[i], a[j], b[j])
            assert gap_sq > 1
            minimum = gap_sq if minimum is None else min(minimum, gap_sq)
    return minimum


def check():
    agents = list(itertools.product(range(2), range(3)))
    starts = [(STARTS[c], LANES[r]) for c, r in agents]
    initial_gap_sq = min(
        squared_gap_at_closest_approach(a, a, b, b)
        for a, b in itertools.combinations(starts, 2)
    )
    assert initial_gap_sq > 1

    h = spread = Q(7, 25)
    beta = Q(24, 25)
    axial_gap = STARTS[1] - STARTS[0]
    assert 2 * h <= axial_gap and spread < 1 and beta**2 == 1 - spread**2
    assert WIDTH > 2 and WIDTH >= 2 * beta
    certificate_squares = (axial_gap - h) ** 2 + (WIDTH - 2 * beta) ** 2
    assert certificate_squares < 1

    worst_gap_sq = initial_gap_sq
    counts = {1: 0, 2: 0, 3: 0}
    for subgroup in itertools.combinations(agents, 4):
        path = four_path(subgroup)
        counts[sum(c == 0 for c, _ in subgroup)] += 1
        worst_gap_sq = min(worst_gap_sq, verify_path(subgroup, path))
    recovery = six_path(agents)
    recovery_gap_sq = verify_path(agents, recovery, retreater=(1, 0))
    reverse_low = agents.index((1, 0))
    retreat = max(phase[reverse_low][0] - STARTS[1] for phase in recovery)
    assert retreat > 0
    return {
        "normalized_strip_width": str(WIDTH),
        "six_aircraft_squared_bound": str(certificate_squares),
        "six_aircraft_recovery_retreat": str(retreat),
        "six_aircraft_recovery_minimum_squared_separation": str(recovery_gap_sq),
        "four_aircraft_paths_by_forward_count": counts,
        "four_aircraft_paths_total": sum(counts.values()),
        "minimum_squared_path_separation": str(worst_gap_sq),
        "minimum_transverse_margin": str(min(LANES[0], WIDTH - LANES[-1])),
    }


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
