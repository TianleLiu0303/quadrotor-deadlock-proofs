"""Load the three Fig. 3 executions, keeping the physical simulation clock."""
import hashlib
import json
from pathlib import Path

import numpy as np

from certificates.motion import certify_constant_jerk
from offset_recovery.dynamics import DT, FLIGHT_LIMITS, apply_jerk, arc_lengths

DATA = Path(__file__).with_name("fig3")
METHODS = {"proposed": "CertDAR", "native": "PriDRAM+", "dlsc_author_osqp": "DLSC-GC (OSQP)"}
TRAIL_SAMPLES = 8


def evaluate(states, jerk, dt, times):
    """Evaluate the logged cubic exactly, holding the recorded endpoint."""
    t = np.clip(times, 0, len(jerk) * dt)
    k = np.minimum(np.floor(t / dt).astype(int), len(jerk) - 1)
    return apply_jerk(states[k], jerk[k], (t - k * dt)[..., None, None])


def load():
    if not __debug__:
        raise SystemExit("Run without -O to enable the trajectory checks.")
    scene = json.loads((DATA / "scene.json").read_text(encoding="utf8"))
    assert scene["case"] == "confirm_offset_delivery_04"
    for key, name in METHODS.items():
        path = DATA / f"{key}.npz"
        run = scene["methods"][key]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == run["trace_sha256"]
        with np.load(path, allow_pickle=False) as raw:
            dt = raw["dt"].item()
            n = round(run["finish_s"] / dt)
            states, jerk = raw["states"][:n+1], raw["jerk"][:n]
        assert run["safe"] and dt == DT and len(jerk) == n and abs(n*dt - run["finish_s"]) < 1e-10
        np.testing.assert_allclose(states[0, :, 0], scene["starts"], atol=1e-10, rtol=0)
        np.testing.assert_allclose(states[:, :, 0, 2], .5, atol=1e-10, rtol=0)
        assert np.linalg.norm(states[-1, :, 0] - scene["goals"], axis=1).max() <= .08
        length = arc_lengths(states, jerk, dt, 8).sum()
        assert abs(length - run["route_m"]) < 1e-8
        # Subdivide the same cubics to tighten the hull bounds near corners.
        # The check covers every interval, including the joins at logged ticks.
        steps = 4 * TRAIL_SAMPLES
        dense = evaluate(states, jerk, dt, np.arange(n*steps+1) * (dt/steps))
        np.testing.assert_allclose(dense[::steps], states, atol=1e-11, rtol=0)
        # Logged inputs at the jerk limit can round to 8.000000000000002.
        bounds = certify_constant_jerk(
            dense, np.repeat(jerk, steps, axis=0), dt/steps,
            workspace_lower=[-5, -5], workspace_upper=[5, 5], obstacles=scene["walls"],
            wall_clearance=.100, pair_clearance=.270, speed_limit=FLIGHT_LIMITS[0],
            acceleration_limit=FLIGHT_LIMITS[1], jerk_limit=FLIGHT_LIMITS[2]+1e-12,
        )
        assert bounds.certified, (key, bounds)
        if "berth_m" in run:
            assert np.linalg.norm(states[:, 5, 0, :2] - run["berth_m"], axis=1).min() < 1e-7
        run.update(states=states, jerk=jerk, dt=dt, trail=dense[::steps//TRAIL_SAMPLES, :, 0, :2])
        print(f"{name}: {n} ticks, {n*dt:.3f} s, {length:.3f} m, "
              f"separation >= {bounds.pair_lower_m:.6f} m, wall >= {bounds.wall_lower_m:.6f} m")
    return scene


if __name__ == "__main__":
    load()
