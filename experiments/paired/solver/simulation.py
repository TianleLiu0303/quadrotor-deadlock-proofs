"""Noisy position feedback and the 200 Hz geometric controller."""

import os
import ctypes as ct
from pathlib import Path
import numpy as np

DT = 0.005
HERE = Path(os.environ["CERTDAR_NATIVE"])
_lib = None


def _library():
    global _lib
    if _lib is None:
        _lib = ct.CDLL(str(HERE / "tracker.so"))
        data = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        _lib.fly6.argtypes = [ct.c_int] * 3 + [data] * 3
        _lib.fly6.restype = ct.c_int
    return _lib


def fly(state0, ref, errors, start_tick=0, sub=2):
    """Run one segment with an additive Cartesian error at each 5 ms tick.

    ref[M,6,4,3] supplies p,v,a,j at the LEFT endpoint of each tick.
    errors[M,6,3] is added only to feedback positions. The output comprises
    actual positions, velocities, quaternions (scalar first), body rates and
    rotor thrusts in trace[M*sub+1,6,17], and the rotor saturation count.
    Always integrate from launch to preserve observer memory.
    """
    assert start_tick == 0
    ref = np.ascontiguousarray(ref, dtype=np.float64)
    errors = np.ascontiguousarray(errors, dtype=np.float64)
    M = len(ref)
    if ref.shape != (M, 6, 4, 3) or errors.shape != (M, 6, 3):
        raise ValueError("expected (M,6,4,3) and (M,6,3)")
    if not (np.isfinite(ref).all() and np.isfinite(errors).all()):
        raise ValueError("nonfinite reference or error")
    if int(sub) != sub or sub < 1 or int(start_tick) != start_tick or start_tick < 0:
        raise ValueError("invalid substep count or tick index")
    sub, start_tick = int(sub), int(start_tick)
    trace = np.empty((M * sub + 1, 6, 17), dtype=np.float64)
    if state0 is None:
        if not M:
            raise ValueError("missing initial state")
        trace[0] = 0.0
        trace[0, :, :6] = ref[0, :, :2].reshape(6, 6)
        trace[0, :, 6] = 1.0
        trace[0, :, 13:] = 0.032 * 9.81 / 4
    else:
        if np.shape(state0) != (6, 17):
            raise ValueError("expected initial state of shape (6,17)")
        trace[0] = state0
    clips = _library().fly6(M, start_tick, sub, ref, errors, trace)
    if not np.isfinite(trace).all():
        raise FloatingPointError("nonfinite integrated state")
    return trace, clips


def accel(trace_indices_states, times_s):
    """True world acceleration for scoring. Supply absolute simulation times."""
    q = np.asarray(trace_indices_states, dtype=float)
    times = np.atleast_1d(times_s)
    if q.ndim == 2:
        q = q[None]
    if q.shape != (len(times), 6, 17) or times.ndim != 1:
        raise ValueError("expected (M,6,17) and (M,)")
    t = 2 * np.pi * times[:, None, None]
    i = np.arange(6)[:, None]
    wind = np.array([0.060, 0.050, 0.035]) * np.sin(
        t * np.array([0.41, 0.33, 0.29]) + (0.81 * i + np.array([0.23, 1.21, 2.44]))
    )
    gain = 1.0 + 0.004 * np.sin(t * 4.0 + (1.34 * i + 1.57 * np.arange(4)))
    thrust = np.sum(q[:, :, 13:] * gain, axis=-1, keepdims=True)
    quat = q[:, :, 6:10]
    w, x, y, z = np.moveaxis(quat / np.linalg.norm(quat, axis=-1, keepdims=True), -1, 0)
    b3 = np.stack([2 * (x * z + w * y), 2 * (y * z - w * x), 1 - 2 * (x * x + y * y)], axis=-1)
    return thrust / 0.032 * b3 - np.array([0.0, 0.0, 9.81]) + wind
