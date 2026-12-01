"""Replay archived bounded-jerk plans on disturbed six-DoF quadrotors."""

import argparse
import csv
from dataclasses import asdict, dataclass
import hashlib
import io
import json
from pathlib import Path
import tarfile

import numpy as np


@dataclass(frozen=True)
class Model:
    mass_kg: float = 0.032
    inertia_kg_m2: tuple = (1.40e-5, 1.40e-5, 2.17e-5)
    arm_m: float = 0.046
    yaw_coefficient_m: float = 0.0060
    rotor_limit_N: float = 0.185
    rotor_time_constant_s: float = 0.012
    gravity_mps2: float = 9.81
    position_gain_s2: float = 81.0
    velocity_gain_s: float = 15.0
    attitude_gain_Nm: float = 0.037
    rate_gain_Nms: float = 0.00160
    wind_amplitude_mps2: tuple = (0.060, 0.050, 0.035)
    wind_frequency_hz: tuple = (0.41, 0.33, 0.29)
    rotor_gain_amplitude: float = 0.004
    rotor_gain_frequency_hz: float = 4.0
    control_step_s: float = 0.005


def norm(v):
    return np.sqrt(np.sum(v * v, axis=-1))


def cross(x, y):
    ax, ay, az = x.T
    bx, by, bz = y.T
    return np.stack((ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx), axis=1)


def normalized_derivative(v, derivative):
    length = norm(v)[:, None]
    unit = v / length
    return unit, (derivative - unit * np.sum(unit * derivative, axis=1, keepdims=True)) / length


def attitude(q):
    """World-from-body rotation for one unit quaternion per aircraft."""
    w, x, y, z = (q / norm(q)[:, None]).T
    return np.stack((
        1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y),
        2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x),
        2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y),
    ), axis=1).reshape(-1, 3, 3)


def vee_skew(matrix):
    return 0.5 * np.stack((matrix[:, 2, 1] - matrix[:, 1, 2],
                           matrix[:, 0, 2] - matrix[:, 2, 0],
                           matrix[:, 1, 0] - matrix[:, 0, 1]), axis=1)


class Execution:
    def __init__(self, flight, world, parameters):
        self.model = parameters
        self.states = flight["states"]
        self.jerk = flight["jerk"]
        self.dt = float(flight["dt"])
        self.fleet = len(self.states[0])
        self.duration = len(self.jerk) * self.dt
        self.goals = flight["goals"]
        self.lower = world["lower"]
        self.upper = world["upper"]
        self.boxes = world["walls"]
        self.gravity = np.array([0.0, 0.0, parameters.gravity_mps2])
        self.inertia = np.array(parameters.inertia_kg_m2)
        hand = np.arange(self.fleet)[:, None]
        self.heading = np.broadcast_to([1.0, 0.0, 0.0], (self.fleet, 3))
        self.wind_phase = hand * 0.81 + np.array([0.23, 1.21, 2.44])
        self.rotor_phase = hand * 1.34 + np.arange(4) * 1.57
        x = parameters.arm_m / np.sqrt(2) * np.array([1.0, -1.0, -1.0, 1.0])
        y = parameters.arm_m / np.sqrt(2) * np.array([1.0, 1.0, -1.0, -1.0])
        spin = parameters.yaw_coefficient_m * np.array([1.0, -1.0, 1.0, -1.0])
        self.alloc = np.stack((np.ones(4), y, -x, spin), axis=0)
        self.unmix = np.linalg.inv(self.alloc)

    def reference(self, times):
        time_indices = np.minimum(np.floor(times / self.dt + 1e-10).astype(int), len(self.jerk) - 1)
        tau = (times - time_indices * self.dt)[:, None, None]
        pos, vel, acc = np.moveaxis(self.states[time_indices], 2, 0)
        jerk = self.jerk[time_indices]
        return (pos + tau * (vel + tau * (acc / 2 + tau * jerk / 6)),
                vel + tau * (acc + tau * jerk / 2), acc + tau * jerk, jerk)

    def disturbance(self, times):
        t = np.asarray(times)[..., None, None]
        w = np.array(self.model.wind_amplitude_mps2) * np.sin(
            2 * np.pi * t * np.array(self.model.wind_frequency_hz) + self.wind_phase)
        gain = 1 + self.model.rotor_gain_amplitude * np.sin(
            2 * np.pi * t * self.model.rotor_gain_frequency_hz + self.rotor_phase)
        return w, gain

    def controller(self, state, reference, wind, gain):
        p = self.model
        pos, vel = state[:, :3], state[:, 3:6]
        R = attitude(state[:, 6:10])
        w = state[:, 10:13]
        total_thrust = np.sum(gain * state[:, 13:], axis=1)
        acceleration = total_thrust[:, None] / p.mass_kg * R[:, :, 2] - self.gravity + wind
        x, v, a, j = reference
        ev = vel - v
        correction = a + self.gravity - p.position_gain_s2 * (pos - x) - p.velocity_gain_s * ev
        dcorrection = j - p.position_gain_s2 * ev - p.velocity_gain_s * (acceleration - a)
        b3, b3dot = normalized_derivative(correction, dcorrection)
        b2, b2dot = normalized_derivative(cross(b3, self.heading), cross(b3dot, self.heading))
        b1 = cross(b2, b3)
        b1dot = cross(b2dot, b3) + cross(b2, b3dot)
        Rd = np.stack((b1, b2, b3), axis=2)
        dRd = np.stack((b1dot, b2dot, b3dot), axis=2)
        wd = vee_skew(np.swapaxes(Rd, 1, 2) @ dRd)
        Rd_to_R = np.swapaxes(R, 1, 2) @ Rd
        eR = -vee_skew(Rd_to_R)
        transported_w = (Rd_to_R @ wd[:, :, None])[:, :, 0]
        ew = w - transported_w
        moment = (-p.attitude_gain_Nm * eR - p.rate_gain_Nms * ew
                  + cross(w, self.inertia * w) - self.inertia * cross(w, transported_w))
        thrust = p.mass_kg * np.sum(correction * R[:, :, 2], axis=1)
        command = np.column_stack((thrust, moment)) @ self.unmix.T
        return np.clip(command, 0, p.rotor_limit_N), np.sum((command < 0) | (command > p.rotor_limit_N))

    def rhs(self, state, command, wind, gain):
        p = self.model
        w = state[:, 10:13]
        q = state[:, 6:10]
        quat_dot = 0.5 * np.column_stack((-np.sum(q[:, 1:] * w, axis=1),
                                          q[:, :1] * w + cross(q[:, 1:], w)))
        rotors = state[:, 13:]
        wrench = (rotors * gain) @ self.alloc.T
        b3 = attitude(q)[:, :, 2]
        acceleration = wrench[:, :1] / p.mass_kg * b3 - self.gravity + wind
        angular_acceleration = (wrench[:, 1:] - cross(w, self.inertia * w)) / self.inertia
        return np.concatenate((state[:, 3:6], acceleration, quat_dot, angular_acceleration,
                               (command - rotors) / p.rotor_time_constant_s), axis=1)

    def integrate(self, subdivisions):
        p = self.model
        h = p.control_step_s / subdivisions
        steps = round(self.duration / h)
        assert abs(steps * h - self.duration) < 1e-9 and steps % subdivisions == 0
        times = np.arange(steps + 1) * h
        refs = self.reference(times)
        wind, gain = self.disturbance(np.arange(2 * steps + 1) * (h / 2))
        trace = np.empty((steps + 1, self.fleet, 17))
        state = np.zeros((self.fleet, 17))
        state[:, :3], state[:, 3:6] = self.states[0, :, 0], self.states[0, :, 1]
        state[:, 6] = 1
        state[:, 13:] = p.mass_kg * p.gravity_mps2 / 4
        trace[0] = state
        command = state[:, 13:]
        clipped = 0
        for i in range(steps):
            w0, w1, w2 = wind[2 * i:2 * i + 3]
            g0, g1, g2 = gain[2 * i:2 * i + 3]
            if i % subdivisions == 0:
                command, count = self.controller(state, (q[i] for q in refs), w0, g0)
                clipped += int(count)
            k1 = self.rhs(state, command, w0, g0)
            k2 = self.rhs(state + (h / 2) * k1, command, w1, g1)
            k3 = self.rhs(state + (h / 2) * k2, command, w1, g1)
            k4 = self.rhs(state + h * k3, command, w2, g2)
            state = state + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
            state[:, 6:10] /= norm(state[:, 6:10])[:, None]
            trace[i + 1] = state
        return times, refs, trace, clipped

    def evaluate(self, times, refs, trace, clipped, limits, comparison):
        position = trace[:, :, :3]
        planar = position[:, :, :2]
        step = times[1] - times[0]
        error = norm(position - refs[0])
        i, j = np.triu_indices(self.fleet, 1)
        separation = norm(position[:, i, :] - position[:, j, :])
        separation_planar = norm(planar[:, i, :] - planar[:, j, :])
        delta = np.maximum(np.maximum(self.boxes[:, 0] - planar[:, :, None, :],
                                      planar[:, :, None, :] - self.boxes[:, 1]), 0)
        box_distance = norm(delta)
        map_distance = np.minimum(planar - self.lower, self.upper - planar)
        sampled_wall = float(min(box_distance.min(), map_distance.min()))
        vel = trace[:, :, 3:6]
        speed = norm(vel)
        speed_error = norm(vel - refs[1])
        pair_speed = norm(vel[:, i, :] - vel[:, j, :])
        admitted_tube = 0.005
        goal_errors = norm(position[-1] - np.column_stack((self.goals, np.full(self.fleet, limits["altitude_m"]))))
        end_speed = speed[-1]
        ref_wall = float(comparison["minimum_wall_bound_m"])
        ref_pair = float(comparison["minimum_separation_bound_m"])
        # The tightened-reference premise uses the existing continuous verifier's
        # separately archived bounds. Peak measured tracking error is a sample metric.
        p = self.model
        max_accel = (4 * p.rotor_limit_N * (1 + p.rotor_gain_amplitude) / p.mass_kg
                     + p.gravity_mps2 + norm(np.array(p.wind_amplitude_mps2)))
        half_step = step / 2
        # Taylor allowances quantify between-node variation under the model if
        # the integrated node states are exact. They do not bound RK4 node error.
        wall_drift = float(speed.max() * half_step + max_accel * half_step ** 2 / 2)
        pair_drift = float(pair_speed.max() * half_step + max_accel * half_step ** 2)
        error_drift = float(speed_error.max() * half_step
                            + (max_accel + limits["acceleration_mps2"]) * half_step ** 2 / 2)
        return dict(integration_step_s=float(step), duration_s=float(times[-1]),
                    max_tracking_error_m=float(error.max()), rms_tracking_error_m=float(np.sqrt(np.mean(error ** 2))),
                    minimum_pair_distance_m=float(separation.min()), minimum_planar_pair_distance_m=float(separation_planar.min()),
                    minimum_wall_distance_m=sampled_wall,
                    minimum_altitude_m=float(position[:, :, 2].min()), maximum_altitude_m=float(position[:, :, 2].max()),
                    max_speed_mps=float(speed.max()), max_terminal_error_m=float(goal_errors.max()),
                    max_terminal_speed_mps=float(end_speed.max()), min_rotor_N=float(trace[:, :, 13:].min()),
                    max_rotor_N=float(trace[:, :, 13:].max()), clipped_rotor_commands=clipped,
                    sampled_clearance_pass=bool(separation.min() >= limits["separation_m"] and sampled_wall >= limits["radius_m"]),
                    sampled_goals_reached=int(np.count_nonzero((goal_errors <= 0.08) & (end_speed <= 0.05))),
                    reference_wall_lower_m=ref_wall, reference_pair_lower_m=ref_pair,
                    wall_intersample_allowance_m=wall_drift, pair_intersample_allowance_m=pair_drift,
                    tracking_intersample_allowance_m=error_drift,
                    trial_tube_m=admitted_tube, sampled_error_within_trial_tube=bool(error.max() <= admitted_tube),
                    reference_within_tightened_clearance=bool(ref_wall >= limits["radius_m"] + admitted_tube
                                                            and ref_pair >= limits["separation_m"] + 2 * admitted_tube))


def run_case(archive, case, parameters, comparison, destination):
    with tarfile.open(archive) as package:
        source = package.extractfile(f"cases/{case}/execution.npz").read()
        map_source = package.extractfile(f"cases/{case}/map.npz").read()
        limits = json.load(package.extractfile(f"cases/{case}/protocol.json"))["limits"]
        summary = json.load(package.extractfile(f"cases/{case}/summary.json"))
    assert hashlib.sha256(source).hexdigest() == summary["flight_sha256"] == comparison["trace_sha256"]
    assert comparison["accepted"] == "True" and comparison["dynamics_clearance_pass"] == "True"
    flight, world = np.load(io.BytesIO(source)), np.load(io.BytesIO(map_source))
    execution = Execution(flight, world, parameters)
    assert abs(execution.duration - float(comparison["finish_s"])) < 1e-9
    np.testing.assert_allclose(execution.states[0, :, 0, :2], flight["starts"], atol=1e-10, rtol=0)
    results = dict(case=case, n=execution.fleet, source_reference_sha256=summary["flight_sha256"],
                   source_map_sha256=hashlib.sha256(map_source).hexdigest(), trace={})
    positions = {}
    for subdivisions in (1, 2):
        times, refs, trace, clipped = execution.integrate(subdivisions)
        metrics = execution.evaluate(times, refs, trace, clipped, limits, comparison)
        print(case, subdivisions, json.dumps(metrics), flush=True)
        results["trace"][str(subdivisions)] = metrics
        positions[subdivisions] = trace[:, :, :3]
        if subdivisions == 2:
            np.savez_compressed(destination / f"{case}_tracking.npz", time=times,
                                state=trace, positions_ref=refs[0], walls=execution.boxes,
                                lower=execution.lower, upper=execution.upper)
    results["mesh_common_nodes_max_position_difference_m"] = float(norm(positions[1] - positions[2][::2]).max())
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("comparison_csv", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--case", action="append", choices=("original", "upper_out"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    parameters = Model()
    cases = args.case or ("original", "upper_out")
    with args.comparison_csv.open(encoding="utf-8", newline="") as stream:
        comparison = {row["case"]: row for row in csv.DictReader(stream) if row["method"] == "proposed"}
    archive_digest = hashlib.sha256(args.archive.read_bytes()).hexdigest()
    summary = dict(model=asdict(parameters), source_archive_sha256=archive_digest,
                   comparison_csv_sha256=hashlib.sha256(args.comparison_csv.read_bytes()).hexdigest(),
                   results=[run_case(args.archive, name, parameters, comparison[name], args.output_dir) for name in cases])
    (args.output_dir / "tracking_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
