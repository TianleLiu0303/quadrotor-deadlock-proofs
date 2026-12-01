"""Check the straight-passage detector on synthetic safe snapshots."""

from types import SimpleNamespace

import numpy as np

from .straight_passage import linear_exchange_proofs, minimum_hitting_set, packing_proofs


def make_corridor(width):
    return SimpleNamespace(
        lower=np.array([-2.0, -width / 2]),
        upper=np.array([2.0, width / 2]),
        walls=np.empty((0, 2, 2)),
        radius=0.10,
        separation=0.27,
    )


def main():
    pair = np.array([[-0.25, 0.0], [0.25, 0.0]])
    pair_goals = np.array([[1.6, 0.0], [-1.6, 0.0]])
    pair_checks = list(linear_exchange_proofs(make_corridor(0.4), pair, pair_goals, range(2), 0, 0.08))
    assert len(pair_checks) == 1 and pair_checks[0]["center_width_m"] < 0.27

    group = np.array([[-0.132, -0.18], [-0.132, 0.095], [0.132, -0.095], [0.132, 0.18]])
    goals = group.copy()
    goals[:, 0] = [1.6, 1.6, -1.6, -1.6]
    assert min(np.linalg.norm(group[i] - group[j]) for i in range(4) for j in range(i)) >= 0.27
    corridor = make_corridor(0.6)
    assert not list(linear_exchange_proofs(corridor, group, goals, range(4), 0, 0.08))
    packing = packing_proofs(corridor, group, goals, range(4), 0, 0.08)
    assert len(packing) == 1 and packing[0]["boundary_pair_max_m"] < 0.27
    assert not packing_proofs(make_corridor(1.0), group, goals, range(4), 0, 0.08)
    assert minimum_hitting_set([packing[0]["aircraft"]], 4) == (0,)

    print(f"Pair exchange bound: {pair_checks[0]['center_width_m']:.6f} m")
    print(f"Four-aircraft first-advance bound: {packing[0]['boundary_pair_max_m']:.6f} m")
    print("The wider passage produces no packing witness.")


if __name__ == "__main__":
    main()
