"""Check the continuous-motion bounds on synthetic constant-jerk traces."""

import numpy as np

from certificates.motion import certify_constant_jerk


def example(x0, x_velocity, x_jerk):
    """Propagate all aircraft for one second with zero initial acceleration."""
    states = np.zeros((2, len(x0), 3, 2))
    inputs = np.zeros((1, len(x0), 2))
    states[0, :, 0, 0] = x0
    states[0, :, 1, 0] = x_velocity
    inputs[0, :, 0] = x_jerk
    states[1, :, 0, 0] = np.asarray(x0) + x_velocity + np.asarray(x_jerk) / 6
    states[1, :, 1, 0] = np.asarray(x_velocity) + np.asarray(x_jerk) / 2
    states[1, :, 2, 0] = x_jerk
    return states, inputs


def main():
    limits = dict(workspace_lower=[-3, -3], workspace_upper=[3, 3],
                  obstacles=[([1.5, 1.5], [2.5, 2.5])], wall_clearance=.25,
                  pair_clearance=.5, speed_limit=3, acceleration_limit=1,
                  jerk_limit=1)
    states, inputs = example([-1, 1], [.1, .1], [.3, .3])
    safe = certify_constant_jerk(states, inputs, 1, **limits)
    assert safe.certified and np.isclose(safe.pair_lower_m, 2)
    solo = certify_constant_jerk(states[:, :1], inputs[:, :1], 1, **limits)
    assert solo.certified and solo.pair_lower_m is None

    crossing, crossing_inputs = example([-1, 1], [2, -2], [0, 0])
    assert np.all(np.abs(np.diff(crossing[:, :, 0, 0], axis=1)) == 2)
    result = certify_constant_jerk(crossing, crossing_inputs, 1, **limits)
    assert not result.certified and result.pair_lower_m == 0

    blocked = dict(limits, obstacles=[([-.5, -.5], [.5, .5])], wall_clearance=0)
    result = certify_constant_jerk(crossing[:, :1], crossing_inputs[:, :1], 1, **blocked)
    assert not result.certified and result.wall_lower_m == 0

    states[-1, 0, 0, 0] += .1
    try:
        certify_constant_jerk(states, inputs, 1, **limits)
    except ValueError as exc:
        assert "recursion" in str(exc)
    else:
        raise AssertionError("inconsistent state update was accepted")
    print("Motion bounds checked: safe pair, single aircraft, interior collisions, invalid state update.")


if __name__ == "__main__":
    main()
