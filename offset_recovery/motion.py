"""Reference generation, reserved recovery, and clearance verification."""

from dataclasses import dataclass
from functools import partial
from itertools import permutations
from time import perf_counter

import numpy as np

from .dynamics import (
    DT, FLIGHT_LIMITS, apply_jerk, arc_lengths, compatible, hull_for,
    integrate, local_duration, minimum_jerk_controls, pair_hull_bound,
    physical, position_hull, rollout, s_curve_controls, stationary, wall_hull_bound,
)
from .geometry import EPS, PAIR, Sections, path_coordinate
from .refinement import optimize_segment
from .staged import RECOVERY_BUDGET_S, staged_recover

CAP = 0.
RADIO = 2.60
HEIGHT = .50
JERK_WEIGHT = .06


def rest(xy):
    state = np.zeros((*xy.shape[:-1], 3, 3))
    state[..., 0, :2] = xy
    state[..., 0, 2] = HEIGHT
    return state


def pairs_lower(states):
    hull = position_hull(states)
    a, b = np.triu_indices(states.shape[1], 1)
    if not len(a):
        return float('inf')
    return float(pair_hull_bound(hull[:, :, a]-hull[:, :, b]).min())


def bounds(world, states, controls):
    hull = position_hull(states)
    center = hull.mean(axis=1)
    radius = np.linalg.norm(hull-center[:, None], axis=-1).max(axis=1)
    wall = float((world.clearance(center)-radius).min())
    if wall<world.radius:
        edge = min(float((hull-world.lower).min()),float((world.upper-hull).min()))
        square = float(np.abs([world.lower,world.upper]).max())
        wall = max(wall,min(edge,float(wall_hull_bound(hull,world.walls,world_edge=square))))
    relative = pairs_lower(states)
    v, a = states[...,1,:], states[...,2,:]
    limits = [float(max(np.linalg.norm(v, axis=-1).max(),
                        np.linalg.norm(v[:-1]+.5*DT*a[:-1], axis=-1).max())),
              float(np.linalg.norm(a, axis=-1).max()), float(np.linalg.norm(controls, axis=-1).max())]
    return dict(wall_lower_m=wall, pair_lower_m=relative, peak_v_a_jerk=limits,
                certified=bool(wall>=world.radius and relative>=world.separation
                               and np.all(np.asarray(limits) <= np.asarray((world.speed,*FLIGHT_LIMITS[1:]))+EPS)))


def initial_jerk(state, position, ticks):
    remaining = ticks-1-np.arange(ticks)
    horizon = ticks*DT
    terminal = np.vstack((DT**3*(.5*remaining**2+.5*remaining+1/6),
                          DT**2*(remaining+.5),np.full(ticks,DT)))
    drift = apply_jerk(state,np.zeros(3),horizon)
    target = rest(position[None])[0]-drift
    return terminal.T@np.linalg.solve(terminal@terminal.T,target)


def plan_motion(world, start, goal, others=(), *, refine=False, initial=None):
    route = world.route(start, goal, others)
    if route is None:
        return None
    controls = []
    for left, right in zip(route.waypoints[:-1], route.waypoints[1:], strict=True):
        delta = right-left
        distance = np.linalg.norm(delta)
        if distance <= EPS:
            continue
        ticks = max(local_duration(left, right, quantum=1),
                    int(np.ceil(2.05*distance/(world.speed*DT))))
        if not controls and initial is not None and np.linalg.norm(initial[1:])>EPS:
            controls.append(initial_jerk(initial,right,ticks))
        else:
            controls.append(minimum_jerk_controls(np.array([[*delta, 0.]]), ticks)[:, 0])
    seed = np.concatenate(controls) if controls else np.zeros((1,3))
    if not refine or not controls:
        return route, seed, False
    neighbors = [(0, np.broadcast_to(p, (len(seed), 4, 2))) for p in others]
    fitted = refine_motion(world, rest(start[None,:]) if initial is None else initial[None], seed, neighbors)
    return route, seed if fitted is None else fitted, fitted is not None


def refine_motion(world, initial, seed, neighbors):
    states = rollout(initial, seed[:,None,:])
    try:
        solution, _, _ = optimize_segment(states[:,0], neighbors, world.walls,
                                          separation=world.separation+.004, wall_margin=world.radius+.004,
                                          trust=.055, tracking_weight=48., speed_limit=world.speed,
                                          axis_support=True, limit_scale=.98)
    except RuntimeError:
        return None
    updated = np.zeros_like(seed)
    # Preserve the optimized jerk variables and roll out the exact plant.
    updated[:,:2] = solution[len(states)*6:].reshape(-1,2)
    actual = rollout(initial, updated[:,None,:])
    if np.max(np.abs(actual[-1]-states[-1])) > 1e-7 or not bounds(world, actual, updated[:,None,:])['certified']:
        return None
    return updated


def split_brake(q, ticks):
    length = ticks*DT
    middle = -q[:,1]/length -.5*q[:,2]
    first = (middle-q[:,2])/length
    second = -middle/length
    return np.repeat(np.stack((first,second)), ticks, axis=0)


def backup(world, q):
    for ticks in range(2, 17):
        inputs = split_brake(q, ticks)
        if np.linalg.norm(inputs,axis=-1).max() > FLIGHT_LIMITS[2]:
            continue
        result = rollout(q,inputs)
        if bounds(world,result,inputs)['certified']:
            return inputs
    return None


@dataclass(frozen=True)
class Broadcast:
    aircraft: int
    tick: int
    position: np.ndarray
    goal: np.ndarray


class Aircraft:
    def __init__(self, number, world):
        self.number = number
        self.world = world
        self.fields = {}

    def receive_sections(self, first, second):
        key = first.aircraft, second.aircraft
        if key not in self.fields:
            path = self.world.route(second.goal, first.goal)
            self.fields[key] = None if path is None or len(path.waypoints)<2 else Sections(self.world,path.waypoints)
        return self.fields[key]

    def detect(self, own, neighbors):
        results = []
        for other in neighbors:
            if other.tick!=own.tick:
                continue
            if (own.goal-own.position)@(other.goal-other.position) >= 0.:
                continue
            first, second = sorted((own, other), key=lambda msg: msg.aircraft)
            section = self.receive_sections(first,second)
            if section is not None:
                proof = section.check(first.position,second.position,first.goal,second.goal,cap=CAP)
                if proof is not None:
                    results.append(dict(**proof, pair=[first.aircraft,second.aircraft], observer=self.number))
        return results


def exchange(aircraft, states, goals, tick):
    messages = [Broadcast(i,tick,q[0,:2].copy(),goals[i].copy()) for i,q in enumerate(states)]
    return [r for peer, own in zip(aircraft,messages,strict=True)
            for r in peer.detect(own,[m for m in messages if m.aircraft!=own.aircraft and
                                      np.linalg.norm(m.position-own.position)<=RADIO])]


def broadcast_field(aircraft, pair, state, goals, tick):
    i,j = pair
    rows = [Broadcast(k,tick,state[k,0,:2],goals[k]) for k in pair]
    field = aircraft[i].receive_sections(*rows)
    if field is None:
        raise RuntimeError('The conflict pair has no connected static route')
    return field


def impending_pair(states,separation=PAIR):
    a,b = np.triu_indices(states.shape[1],1)
    ranges = np.linalg.norm(states[:,a,0]-states[:,b,0],axis=-1)
    conflicts = np.argwhere(ranges < separation)
    k,i = conflicts[0] if len(conflicts) else np.unravel_index(ranges.argmin(),ranges.shape)
    return (int(a[i]),int(b[i]))


def incoming(world, starts, goals, aircraft, nominal):
    state = rest(starts)
    initial = state
    reserve = backup(world,state)
    if reserve is None:
        raise ValueError('Initial state has no verified brake')
    prefix, received = [], []
    for tick, control in enumerate(nominal):
        reports = exchange(aircraft,state,goals,tick)
        proved = [r for r in reports if r['proved']]
        received.append(dict(tick=tick, reports=reports))
        if proved:
            pairs = {tuple(r['pair']) for r in proved}
            chosen = min(pairs)
            observers = {r['observer'] for r in proved if tuple(r['pair'])==chosen}
            if observers!=set(chosen):
                raise RuntimeError('Peers did not independently agree on the section certificate')
            return initial,state,np.asarray(prefix).reshape((-1,len(starts),3)),reserve,chosen,received,'proved'
        next_state = apply_jerk(state,control,DT)
        tick_safe = bounds(world,np.array([state,next_state]),control[None])['certified']
        new_reserve = backup(world,next_state) if tick_safe else None
        if new_reserve is None:
            pair = impending_pair(rollout(state,nominal[tick:tick+80]))
            return initial,state,np.asarray(prefix).reshape((-1,len(starts),3)),reserve,pair,received,'reserve_guard'
        prefix.append(control)
        state = next_state
        reserve = new_reserve
    return initial,state,np.asarray(prefix),nominal[:0],None,received,'nominal_finished'


@dataclass(frozen=True)
class Leg:
    aircraft: int
    goal: np.ndarray
    jerk: np.ndarray


def yielding_options(world, initial, yielder, first, anchors, ordinary, cap, progress, sign):
    p = initial[yielder]
    shortlist = []
    # Sample low-cost reachable cells on both sides of the through-route.
    points = world.nodes[world.free_nodes(np.delete(initial,yielder,axis=0))]
    for label,candidates in (('A* anchor',anchors),('free space',points)):
        distance = np.linalg.norm(candidates-p,axis=-1)
        gap = path_coordinate(candidates,ordinary[first].waypoints)[0]
        # Free-space points that already clear the through path get tried first.
        allowed = (distance>.10)&(distance<3.)
        if cap:
            allowed &= np.array([sign*progress.at(q) >= sign*progress.at(p)-CAP for q in candidates])
        order = np.lexsort((-gap,distance,np.asarray(gap<PAIR+.012)))
        chosen = []
        for k in order:
            q = candidates[k]
            if not allowed[k] or any(np.linalg.norm(q-r)<.14 for r in chosen):
                continue
            chosen.append(q)
            shortlist.append((label,q))
            if len(chosen)==(4 if label=='A* anchor' else 10):
                break
    return shortlist


def candidate_legs(world, start, goals, yielder, first, q, *, planner=plan_motion):
    positions = start.copy()
    cache = {}

    def move(i, target):
        key = i, tuple(target), positions.tobytes()
        if key not in cache:
            result = planner(world,positions[i],target,np.delete(positions,i,axis=0))
            cache[key] = None if result is None else Leg(i,target,result[1])
        return cache[key]

    yielding = move(yielder,q)
    if yielding is None:
        return None,'cannot_reach_refuge'
    positions[yielder] = q
    passing = move(first,goals[first])
    if passing is None:
        return None,'refuge_blocks_through_route'
    positions[first] = goals[first]
    after = positions.copy()
    followers = [i for i in range(len(start)) if i!=first]
    for order in permutations(followers):
        positions[:] = after
        legs = [yielding,passing]
        for i in order:
            leg = move(i,goals[i])
            if leg is None:
                break
            legs.append(leg)
            positions[i] = goals[i]
        else:
            return legs,'feasible'
    return None,'continuation_blocked'


def schedule(initial, legs, separation=PAIR):
    """Advance leg starts while keeping continuous separation from reservations."""
    applied = np.zeros((0,len(initial),3))
    available = np.zeros(len(initial),dtype=int)
    times = []
    for leg in legs:
        i, plan = leg.aircraft,leg.jerk
        probes = list(range(available[i],len(applied),5))+[len(applied)]
        for tick in probes:
            input_array = np.zeros((max(len(applied),tick+len(plan)),len(initial),3))
            input_array[:len(applied)] = applied
            input_array[tick:tick+len(plan),i] = plan
            if pairs_lower(rollout(initial,input_array)) >= separation+.003:
                applied = input_array
                available[i] = tick+len(plan)
                times.append([i,tick,int(available[i])])
                break
        else:
            raise RuntimeError('A serial collision-free reservation could not be reproduced')
    return applied,times


def smooth_schedule(world, initial, schedule_inputs, times):
    inputs = schedule_inputs.copy()
    improved = 0
    for i,start,end in times:
        states = rollout(initial,inputs)
        hull = position_hull(states)
        others = [(0,hull[start:end,:,j]) for j in range(len(initial)) if j!=i]
        updated = refine_motion(world,states[start,i:i+1],inputs[start:end,i],others)
        if updated is not None:
            trial = inputs.copy()
            trial[start:end,i] = updated
            if bounds(world,rollout(initial,trial),trial)['certified']:
                inputs = trial
                improved += 1
    return inputs,improved


def outward_bound(section, states, reference, signs):
    hull = position_hull(states)
    result = []
    for i,sign in enumerate(signs):
        s0 = section.at(reference[i,0,:2])
        reach = [section.enclosure(lo,hi) for lo,hi in
                 zip(hull[:,:,i].min(axis=1),hull[:,:,i].max(axis=1),strict=True)]
        result.append(max(0.,s0-min(a for a,_ in reach) if sign>0 else max(b for _,b in reach)-s0))
    return result


def sampled_retreat(section, states, reference, signs):
    values = np.array([[section.at(p) for p in row] for row in states[:,:,0,:2]])
    start = np.array([section.at(q[0,:2]) for q in reference])
    return np.maximum(0., ((start-values)*signs).max(axis=0)).tolist()


def recover(world, measured, stopped, goals, pair, field, nominal, backup_inputs, capped,
            *, planner=plan_motion):
    pos = stopped[:,0,:2]
    directions = [1 if field.at(g)>field.at(p) else -1 for g,p in zip(goals,pos,strict=True)]
    options, audit = [], []
    for i,j in (pair, pair[::-1]):
        accepted = 0
        for label,q in yielding_options(world,pos,i,j,nominal[i].anchors,nominal,capped,field,directions[i]):
            row = dict(source=label,yielder=i,first=j,point_m=q.tolist())
            audit.append(row)
            legs, status = candidate_legs(world,pos,goals,i,j,q,planner=planner)
            row['status'] = status
            if legs is None:
                continue
            inputs,times = schedule(stopped,legs,separation=world.separation)
            # Check the complete cap from the same measured state used by the certificate.
            path = np.concatenate((backup_inputs,inputs))
            if capped and max(outward_bound(field,rollout(measured,path),measured,directions)) > CAP:
                row['status'] = 'exceeds_candidate_retreat_cap'
                continue
            inputs,improved = smooth_schedule(world,stopped,inputs,times)
            full = np.concatenate((backup_inputs,inputs))
            states = rollout(measured,full)
            retreat = outward_bound(field,states,measured,directions)
            if capped and max(retreat)>CAP:
                row['status'] = 'refined_path_exceeds_retreat_cap'
                continue
            if not bounds(world,states,full)['certified']:
                row['status'] = 'failed_continuous_replay'
                continue
            length = arc_lengths(states[len(backup_inputs):],inputs,DT,8).sum(axis=0)
            effort = np.square(inputs).sum(axis=(0,2))*DT
            cost = length+JERK_WEIGHT*effort
            row.update(status='certified',schedule=times,optimized_legs=improved,
                       post_request_outward_upper_m=retreat,cost=cost.tolist(),
                       post_request_outward_sampled_m=sampled_retreat(field,states,measured,directions),
                       length_m=length.tolist(),jerk_integral=effort.tolist(),duration_s=len(inputs)*DT)
            options.append((inputs,row))
            accepted += 1
            if accepted>=3:
                break
    if not options:
        return None,audit
    costs = np.asarray([row['cost'] for _,row in options])
    disagreement = costs.max(axis=0)+.25
    scores = np.log(disagreement-costs).sum(axis=1)
    for score,(_,row) in zip(scores,options,strict=True):
        row['log_nash_surplus'] = float(score)
    selected = int(scores.argmax())
    return (options[selected][0],options[selected][1],len(options),disagreement.tolist()),audit


def fit(world, initial, route, parked=(), *, refine=True, fast=False, limits=FLIGHT_LIMITS):
    """Seed with minimum jerk and jointly smooth the route's internal joins."""
    controls = []
    for a, b in zip(route.waypoints[:-1], route.waypoints[1:], strict=True):
        delta = b - a
        d = np.linalg.norm(delta)
        if d < EPS:
            continue
        if fast:
            controls.append(s_curve_controls(np.array([*delta, 0.]), limits))
            continue
        # Sharp time lower bounds of the rest-to-rest quintic plus a small
        # margin for its piecewise constant-jerk realization.
        v, acceleration, jerk = limits
        seconds = 1.05 * max(1.875 * d / v, np.sqrt(5.775 * d / acceleration), np.cbrt(60 * d / jerk))
        ticks = max(4, int(np.ceil(seconds / DT)))
        controls.append(minimum_jerk_controls(np.array([[*delta, 0.]]), ticks)[:, 0])
    seed = np.concatenate(controls) if controls else np.zeros((1, 3))
    trace = integrate(initial, seed)
    if np.max(np.abs(trace[-1, 0, :2] - route.waypoints[-1])) > 1e-7:
        return None
    optimized = False
    if refine and controls:
        neighbors = [(0, np.broadcast_to(p, (len(seed), 4, 2))) for p in parked]
        result = refine_motion(world, initial[None], seed, neighbors)
        if result is not None:
            seed, optimized = result, True
            trace = integrate(initial, seed)
    if not physical(world, trace, seed):
        return None
    hull = hull_for(trace)
    if any(not compatible(hull, stationary(p), world.separation) for p in parked):
        return None
    return seed, trace, optimized


def faster_motion(world, start, goal, others=(), *, refine=False, initial=None):
    route = world.route(start, goal, others)
    if route is None:
        return None
    state = rest(start[None])[0] if initial is None else initial
    result = fit(world, state, route, others, refine=refine, fast=True,
                 limits=(world.speed, *FLIGHT_LIMITS[1:]))
    if result is None:
        return None
    controls, _, optimized = result
    return route, controls, optimized


class RecoveryBackend:
    """The post-stop planner uses the same fast profile in every candidate."""

    Aircraft = Aircraft
    Leg = Leg
    DT = DT
    exchange = staticmethod(exchange)
    plan_motion = staticmethod(faster_motion)
    yielding_options = staticmethod(yielding_options)
    candidate_legs = staticmethod(partial(candidate_legs, planner=faster_motion))
    schedule = staticmethod(schedule)
    rollout = staticmethod(rollout)
    bounds = staticmethod(bounds)
    smooth_schedule = staticmethod(smooth_schedule)
    sampled_retreat = staticmethod(sampled_retreat)
    outward_bound = staticmethod(outward_bound)
    arc_lengths = staticmethod(arc_lengths)
    recover = staticmethod(partial(recover, planner=faster_motion))


def simulate(world, starts, goals):
    """Execute nominal flight, verified braking, and the staged recovery."""
    starts, goals = np.asarray(starts, dtype=float), np.asarray(goals, dtype=float)
    if starts.ndim != 2 or starts.shape[-1] != 2 or len(starts) < 2 or goals.shape != starts.shape:
        raise ValueError("Provide matching planar starts and goals for at least two aircraft")
    if not np.isfinite([starts, goals]).all():
        raise ValueError("Starts and goals must be finite")

    fleet = [Aircraft(i, world) for i in range(len(starts))]
    plans = [plan_motion(world, start, goal, refine=True) for start, goal in zip(starts, goals, strict=True)]
    if any(plan is None for plan in plans):
        raise ValueError("A start and goal have no static route")
    paths, inputs, _ = zip(*plans, strict=True)
    nominal = np.zeros((max(map(len, inputs)), len(starts), 3))
    for index, commands in enumerate(inputs):
        nominal[:len(commands), index] = commands
    initial, measured, prefix, brake, pair, _, trigger = incoming(world, starts, goals, fleet, nominal)
    stopped = rollout(measured, brake)[-1]
    diagnostics = {}
    audit = []
    selected = None
    recovery_time = 0.
    if pair is not None:
        began = perf_counter()
        field = broadcast_field(fleet, pair, measured, goals, len(prefix))
        backend = RecoveryBackend()
        selected, audit = staged_recover(
            backend, backend.recover, diagnostics, world, measured, stopped, goals,
            pair, field, paths, brake, trigger != "proved",
        )
        recovery_time = perf_counter() - began
        if recovery_time >= RECOVERY_BUDGET_S:
            selected = None
            diagnostics["status"] = "budget_exhausted"

    held_ticks = int(np.ceil(recovery_time / DT))
    hold = np.zeros((held_ticks, len(starts), 3))
    recovery = selected[0] if selected is not None else nominal[:0]
    commands = np.concatenate((prefix, brake, hold, recovery))
    states = rollout(initial, commands)
    safety = bounds(world, states, commands)
    arrived = (np.linalg.norm(states[-1, :, 0, :2] - goals, axis=1) < .08) & (
        np.linalg.norm(states[-1, :, 1], axis=1) < .08
    )
    metrics = dict(
        trigger=trigger, trigger_tick=len(prefix), brake_ticks=len(brake), hold_ticks=held_ticks,
        pair=pair, complete=bool(safety["certified"] and arrived.all()), arrivals=int(arrived.sum()),
        flight_s=len(commands) * DT, length_m=float(arc_lengths(states, commands, DT, 8).sum()),
        recovery_wall_s=recovery_time, diagnostics=diagnostics, safety=safety,
        accepted_candidate=selected[1] if selected is not None else None, tried_candidates=len(audit),
    )
    return metrics, states, commands
