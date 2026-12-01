"""Run the six-DoF tracking model on two synthetic bounded-jerk paths."""

import json

import numpy as np

from run_tracking import Execution, Model, norm


def synthetic_execution():
    step = 0.075
    longitudinal_jerk = np.repeat([4.0, -4.0, -4.0, 4.0], 4)
    jerk = np.zeros((len(longitudinal_jerk), 2, 3))
    jerk[:, :, 0] = longitudinal_jerk[:, None]
    states = np.zeros((len(jerk) + 1, 2, 3, 3))
    states[0, :, 0] = [[-0.108, -0.3, 0.5], [-0.108, 0.3, 0.5]]
    for i, command in enumerate(jerk):
        position, velocity, acceleration = np.moveaxis(states[i], 1, 0)
        states[i + 1, :, 0] = (
            position + step * velocity + step**2 / 2 * acceleration + step**3 / 6 * command
        )
        states[i + 1, :, 1] = velocity + step * acceleration + step**2 / 2 * command
        states[i + 1, :, 2] = acceleration + step * command
    goals = np.array([[0.108, -0.3], [0.108, 0.3]])
    np.testing.assert_allclose(states[-1, :, 0, :2], goals, atol=1e-12)
    np.testing.assert_allclose(states[-1, :, 1:], 0.0, atol=1e-12)

    flight = dict(states=states, jerk=jerk, dt=step, goals=goals)
    world = dict(
        lower=np.array([-1.0, -1.0]),
        upper=np.array([1.0, 1.0]),
        walls=np.array([[[-0.5, -0.7], [0.5, -0.5]], [[-0.5, 0.5], [0.5, 0.7]]]),
    )
    return Execution(flight, world, Model())


def main():
    execution = synthetic_execution()
    limits = dict(altitude_m=0.5, separation_m=0.27, radius_m=0.1, acceleration_mps2=1.2)
    # Both aircraft share the same monotone x profile. Their y coordinates
    # are fixed, so the reference pair and wall distances are 0.6 and 0.2 m.
    reference_bounds = dict(minimum_separation_bound_m=0.599, minimum_wall_bound_m=0.199)
    coarse = execution.integrate(subdivisions=1)
    fine = execution.integrate(subdivisions=2)
    metrics = execution.evaluate(*fine, limits, reference_bounds)
    coarse_position = coarse[2][:, :, :3]
    fine_position = fine[2][::2, :, :3]
    metrics["mesh_common_nodes_max_position_difference_m"] = float(
        norm(coarse_position - fine_position).max()
    )
    print(json.dumps(metrics, indent=2))
    if (
        metrics["sampled_goals_reached"] != execution.fleet
        or not metrics["sampled_clearance_pass"]
        or not metrics["sampled_error_within_trial_tube"]
    ):
        raise SystemExit("Synthetic tracking demo failed its sampled checks.")


if __name__ == "__main__":
    main()
