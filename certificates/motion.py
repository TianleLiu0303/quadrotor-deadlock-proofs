"""Bernstein bounds for the archived constant-jerk execution model.

The bounds enclose the whole cubic in each interval in real arithmetic.
This implementation evaluates them in floating point and checks the input
state recursion to a supplied absolute tolerance.
"""

from dataclasses import dataclass
import math

import numpy as np


@dataclass(frozen=True)
class MotionBounds:
    """Geometric lower bounds and kinematic upper bounds in SI units."""

    certified: bool
    pair_lower_m: float | None
    wall_lower_m: float
    speed_upper_mps: float
    acceleration_upper_mps2: float
    jerk_upper_mps3: float


def _nonnegative(value, name):
    value = float(value)
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"{name} must be finite and nonnegative")
    return value


def _array(value, name):
    value = np.asarray(value)
    if np.iscomplexobj(value):
        raise ValueError(f"{name} must contain real values")
    value = np.asarray(value, dtype=float)
    if not np.isfinite(value).all():
        raise ValueError(f"{name} must contain only finite values")
    return value


def _pair_lower_bound(controls):
    if controls.shape[2] == 1:
        return None
    i, j = np.triu_indices(controls.shape[2], k=1)
    relative = controls[:, :, i] - controls[:, :, j]
    direction = relative.mean(axis=1)
    length = np.linalg.norm(direction, axis=-1, keepdims=True)
    np.divide(direction, length, out=direction, where=length > 0)
    projected = np.einsum("tbac,tac->tba", relative, direction).min(axis=1)
    # Coordinate support is still available when the mean is zero.
    coordinate = np.maximum(relative.min(axis=1), -relative.max(axis=1)).max(axis=-1)
    return float(np.maximum(np.maximum(projected, coordinate), 0).min())


def certify_constant_jerk(
    states, jerk, dt, *, workspace_lower, workspace_upper, obstacles=(),
    wall_clearance, pair_clearance, speed_limit, acceleration_limit,
    jerk_limit, state_atol=5e-12,
):
    """Check constant-jerk trajectories against continuous geometric bounds.

    ``states[t, i]`` contains the position, velocity and acceleration of
    aircraft ``i``. Its shape is ``(T + 1, N, 3, D)`` for ``T, N >= 1`` and
    ``D`` equal to two or three. ``jerk`` has shape ``(T, N, D)`` and is
    constant over intervals of ``dt`` seconds. Pair separation and
    kinematic limits use Euclidean norms over all ``D`` coordinates.

    ``workspace_lower`` and ``workspace_upper`` are increasing bounds
    for the first ``M`` coordinates, where ``M`` is two or ``D``.
    ``obstacles`` contains lower and upper corners of closed axis-aligned boxes
    in these coordinates, with shape ``(B, 2, M)``. For 3-D states with
    planar boxes, obstacles and workspace boundaries extend vertically.

    A false ``certified`` means these bounds did not establish safety
    at the supplied thresholds. With one aircraft ``pair_lower_m`` is
    ``None``. A malformed trace or mismatched state update raises
    ``ValueError``. ``state_atol`` applies to the state-update check.
    The geometric bounds use the endpoints computed from the commands.
    """
    states = _array(states, "states")
    jerk = _array(jerk, "jerk")
    lower = _array(workspace_lower, "workspace_lower")
    upper = _array(workspace_upper, "workspace_upper")
    boxes = _array(obstacles, "obstacles")
    dt = _nonnegative(dt, "dt")
    state_atol = _nonnegative(state_atol, "state_atol")
    wall_clearance = _nonnegative(wall_clearance, "wall_clearance")
    pair_clearance = _nonnegative(pair_clearance, "pair_clearance")
    speed_limit = _nonnegative(speed_limit, "speed_limit")
    acceleration_limit = _nonnegative(acceleration_limit, "acceleration_limit")
    jerk_limit = _nonnegative(jerk_limit, "jerk_limit")

    if (states.ndim != 4 or states.shape[0] < 2 or states.shape[1] < 1
            or states.shape[2] != 3 or states.shape[3] not in (2, 3)):
        raise ValueError("states must have shape (T + 1, N, 3, D) with T, N >= 1 and D in {2, 3}")
    if jerk.shape != (states.shape[0] - 1, states.shape[1], states.shape[3]):
        raise ValueError("jerk must have shape (T, N, D)")
    if dt == 0:
        raise ValueError("dt must be positive")
    dimensions = lower.size
    if (dimensions not in (2, states.shape[3]) or lower.shape != (dimensions,)
            or upper.shape != lower.shape or np.any(lower >= upper)):
        raise ValueError("workspace bounds must be matching vectors with lower < upper")
    if boxes.shape == (0,):
        boxes = boxes.reshape(0, 2, dimensions)
    if boxes.ndim != 3 or boxes.shape[1:] != (2, dimensions) or np.any(boxes[:, 0] > boxes[:, 1]):
        raise ValueError("obstacles must have shape (B, 2, M) with lower <= upper")

    try:
        with np.errstate(over="raise", invalid="raise"):
            p, v, a = np.moveaxis(states[:-1], 2, 0)
            jerk_step = dt * jerk
            end_a = a + jerk_step
            end_v = v + dt * (a + jerk_step / 2)
            end_p = p + dt * (v + dt * (a / 2 + jerk_step / 6))
            expected = np.stack((end_p, end_v, end_a), axis=2)
            if not np.allclose(expected, states[1:], rtol=0, atol=state_atol):
                raise ValueError("states do not satisfy the constant-jerk recursion")

            controls = np.stack((p, p + dt * v / 3,
                                 p + dt * (2 * v / 3 + dt * a / 6), end_p), axis=1)
            pair = _pair_lower_bound(controls)
            planar = controls[..., :dimensions]
            lo, hi = planar.min(axis=1), planar.max(axis=1)
            boundary_gap = min(float((lo - lower).min()), float((upper - hi).min()))
            obstacle_gap = math.inf
            for box_lower, box_upper in boxes:
                gap = np.maximum(np.maximum(box_lower - hi, lo - box_upper), 0)
                obstacle_gap = min(obstacle_gap, float(np.linalg.norm(gap, axis=-1).min()))
            wall = min(boundary_gap, obstacle_gap)
            speed = max(float(np.linalg.norm(points, axis=-1).max())
                        for points in (v, v + dt * a / 2, end_v))
            acceleration = max(float(np.linalg.norm(points, axis=-1).max())
                               for points in (a, end_a))
            peak_jerk = float(np.linalg.norm(jerk, axis=-1).max())
    except FloatingPointError as exc:
        raise ValueError("trajectory magnitudes exceed floating-point range") from exc

    certified = (wall >= wall_clearance and obstacle_gap > 0
                 and (pair is None or pair >= pair_clearance)
                 and speed <= speed_limit and acceleration <= acceleration_limit
                 and peak_jerk <= jerk_limit)
    return MotionBounds(certified, pair, wall, speed, acceleration, peak_jerk)
