"""Compute plans from sensors, then fly them. No archived optimizer outputs are read."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
INPUT_SHA = "0a5b29e312e7bb51700f0c16af5e21b610e705b732bdb030468a9f015041eb03"
METHODS = dict(plain="Plain", scan="Scan", prune="Prune", bound="Guide")


def inputs():
    payload = (HERE / "inputs.json").read_bytes()
    if hashlib.sha256(payload).hexdigest() != INPUT_SHA:
        raise ValueError("Frozen approach inputs or link traces changed")
    return json.loads(payload)


def initialize(out):
    if not __debug__ or not sys.platform.startswith("linux"):
        raise RuntimeError("Use Linux (or WSL2) with Python assertions enabled")
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    build = out.resolve() / "native"
    build.mkdir(parents=True, exist_ok=True)
    os.environ["CERTDAR_NATIVE"] = str(build)
    cxx = os.environ.get("CXX", "g++")
    for name, standard in (("tracker", "c++11"), ("box_native", "c++17")):
        subprocess.run(
            [
                cxx,
                "-O3",
                "-std=" + standard,
                "-fPIC",
                "-shared",
                str(HERE / "solver" / (name + ".cpp")),
                "-o",
                str(build / (name + ".so")),
            ],
            check=True,
        )
    import clarabel
    import numpy
    import scipy

    return dict(
        python=platform.python_version(),
        system=platform.system(),
        arch=platform.machine(),
        numpy=numpy.__version__,
        scipy=scipy.__version__,
        clarabel=clarabel.__version__,
        input_sha256=INPUT_SHA,
        compiler=subprocess.check_output([cxx, "--version"], text=True).splitlines()[0],
    )


def trials(protocol, quick):
    # Preserve the historical rotating/reversed order, omitting an unpublished pilot arm.
    order = ("plain", "scan", None, "prune", "bound")
    for rep in (0, 1):
        for i, name in enumerate(protocol["order"]):
            if quick and name not in ("S01_A", "S01_B"):
                continue
            k = i % len(order)
            arms = order[k:] + order[:k]
            yield rep, name, [a for a in (arms[::-1] if rep else arms) if a]


def compute(out, quick=False):
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(f"Choose an empty output directory, found files in {out}")
    cfg = inputs()
    env = initialize(out)
    import numpy as np
    from .solver import experiment, reference, plant, elbows, score

    plant.dump(out / "environment.json", dict(env, quick=quick))
    flights = out / "trials"
    flights.mkdir(exist_ok=False)
    world = reference.setup()
    total = 16 if quick else 384
    num = 0
    start = perf_counter()
    for rep, name, arms in trials(cfg, quick):
        case = cfg["cases"][name]
        rtt = cfg["rtt_us"][case["link"]]
        folder = flights / name
        folder.mkdir(exist_ok=True)
        z0 = plant.read(case, case["physical"])
        goals = np.array(case["goals"])
        t0 = perf_counter()
        q, u, k = reference.approach(world, z0, goals, case["release"], case["heading_deg"])
        assert elbows.tube(q, u) and np.max(abs(q[:, :, 0, 0])) < 1.0
        prep = perf_counter() - t0
        # The simulator integrates physical time; CPU integration cost is not a flight delay.
        ref = np.concatenate([plant.reference(q, u), plant.hold(q[-1, :, 0], 60)])
        state = plant.track(case, ref)[-1]
        t0 = perf_counter()
        z = plant.read(case, state)
        prep += perf_counter() - t0 + rtt[1] * 1.0e-6
        park = q[-1].copy()
        park[:, 1:] = 0.0
        ingress = folder / "ingress.npz"
        if rep == 0:
            np.savez_compressed(ingress, q=q, u=u, k=k, z=z, state=state)
        else:
            with np.load(ingress) as previous:
                for key, x in dict(q=q, u=u, z=z, state=state).items():
                    assert np.max(abs(previous[key] - x)) < 1e-11
        for arm in arms:
            tag = folder / f"{rep}_{METHODS[arm]}"
            tag.mkdir()
            rec, messages, jerk, cp = experiment.plan(world, park, z, goals, arm, prep, rtt)
            plant.dump(tag / "record.json", rec)
            plant.dump(tag / "messages.json", messages)
            np.savez_compressed(tag / "plan.npz", jerk=jerk, cp=cp)
            main, positions = score.assess(case, q, u, state, jerk, rec, 2)
            fine, _ = score.assess(case, q, u, state, jerk, rec, 4)
            plant.dump(tag / "flight.json", dict(main=main, fine=fine))
            np.savez_compressed(tag / "track.npz", xyz=positions, dt=plant.DT)
            num += 1
            print(
                f"[{num}/{total}] {name} {rep} {METHODS[arm]} {rec['status']} "
                f"{rec['compute']:.3f}s safe={main['safe_finish'] and fine['safe_finish']}",
                flush=True,
            )
    plant.dump(out / "completed.json", dict(seconds=perf_counter() - start, trials=num))
    assert num == total


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--quick", action="store_true")
    args = parser.parse_args()
    compute(args.output, args.quick)
