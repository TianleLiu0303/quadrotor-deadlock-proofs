"""Grid routes and conservative continuous exchange certificates on planar maps."""

from dataclasses import dataclass
from functools import cached_property
from heapq import heappop, heappush
from math import ceil, hypot

import numpy as np
from scipy.spatial import ConvexHull


BODY = .10
PAIR = .27
CAP = .05
GRID = .025
NAV = .050
CLEAR = .008
EPS = 1e-9
ADJACENT = [(x, y, hypot(x, y)) for x in (-1, 0, 1)
            for y in (-1, 0, 1) if x or y]


def tile_rectangles(mask, origin, size):
    """Merge runs of identical occupied intervals in consecutive rows."""
    active, boxes = {}, []
    for y, row in enumerate(np.vstack((mask, np.zeros((1, mask.shape[1]), dtype=bool)))):
        edges = np.flatnonzero(np.diff(np.r_[False, row, False]))
        runs = {tuple(pair) for pair in edges.reshape(-1, 2)}
        for x0, x1 in sorted(active.keys()-runs):
            begin = active.pop((x0, x1))
            boxes.append(origin+size*np.array([[x0, begin], [x1, y]]))
        for run in sorted(runs-active.keys()):
            active[run] = y
    return np.asarray(boxes,dtype=float).reshape(-1,2,2)


@dataclass(frozen=True)
class Route:
    anchors: np.ndarray
    waypoints: np.ndarray


class Map:
    def __init__(self, occupancy, origin, *, radius=BODY, separation=PAIR,
                 cell=GRID, navigation=NAV, lattice_offset=.5, speed=.72):
        self.occupancy = np.asarray(occupancy,dtype=bool)
        self.lower = np.asarray(origin,dtype=float)
        if self.occupancy.ndim!=2 or min(self.occupancy.shape)<4 or self.lower.shape!=(2,) or not np.isfinite(self.lower).all():
            raise ValueError('Provide a planar occupancy grid and a finite two-dimensional origin')
        occupancy = self.occupancy
        self.radius = radius
        self.separation = separation
        self.cell = cell
        self.navigation = navigation
        self.speed = speed
        self.upper = self.lower+cell*np.asarray(occupancy.shape[::-1])
        self.walls = tile_rectangles(occupancy, self.lower, cell)
        nu = np.rint((self.upper-self.lower)/navigation).astype(int)
        self.shape = int(nu[1]), int(nu[0])
        yy, xx = np.indices(self.shape)
        self.nodes = self.lower+navigation*(np.stack((xx, yy), axis=-1)+lattice_offset)
        half_edge = navigation/np.sqrt(2)
        self.nav_free = self.clearance(self.nodes) >= radius+CLEAR+half_edge

    def clearance(self, positions):
        """Distance to the union of occupied rectangles and the world boundary."""
        distance = np.minimum(positions-self.lower, self.upper-positions).min(axis=-1)
        for lo, hi in self.walls:
            delta = np.maximum(np.maximum(lo-positions, positions-hi), 0.)
            distance = np.minimum(distance, np.linalg.norm(delta, axis=-1))
        return distance

    def free_nodes(self, parked):
        cells = self.nav_free.copy()
        for p in parked:
            cells &= np.linalg.norm(self.nodes-p, axis=-1) >= self.separation+CLEAR+self.navigation/np.sqrt(2)
        return cells

    def segment_clear(self, start, end, parked):
        distance = np.linalg.norm(end-start)
        steps = max(1, ceil(distance/.03))
        samples = np.linspace(start, end, steps+1)
        uncertainty = distance/(2*steps)
        margin = self.radius+CLEAR+uncertainty
        lo, hi = np.minimum(start, end), np.maximum(start, end)
        if np.any(lo-self.lower < margin) or np.any(self.upper-hi < margin):
            return False
        nearby = self.walls[((self.walls[:, 0] <= hi+margin) &
                             (self.walls[:, 1] >= lo-margin)).all(axis=1)]
        if len(nearby):
            delta = np.maximum(np.maximum(nearby[None, :, 0]-samples[:, None],
                                          samples[:, None]-nearby[None, :, 1]), 0.)
            if np.linalg.norm(delta, axis=-1).min() < margin:
                return False
        edge = end-start
        length2 = max(float(edge@edge),EPS**2)
        for obstacle in parked:
            fraction = np.clip((obstacle-start)@edge/length2,0.,1.)
            if np.linalg.norm(obstacle-(start+fraction*edge)) < self.separation+EPS:
                return False
        return True

    def shortcuts(self, points, parked):
        result, i = [points[0]], 0
        while i < len(points)-1:
            j = len(points)-1
            while j > i+1 and not self.segment_clear(points[i], points[j], parked):
                j -= 1
            result.append(points[j])
            i = j
        return np.asarray(result)

    def route(self, start, goal, parked=()):
        if np.linalg.norm(goal-start) < EPS:
            return Route(np.array([start]), np.array([start]))
        if self.segment_clear(start, goal, parked):
            straight = np.linspace(start, goal, 1+max(1, ceil(np.linalg.norm(goal-start)/self.navigation)))
            return Route(straight, straight[[0, -1]])
        cells = self.free_nodes(parked)
        indices = np.argwhere(cells)
        lattice = self.nodes[cells]

        def links(point):
            distances = np.linalg.norm(lattice-point, axis=-1)
            return {tuple(indices[j]): float(distances[j]) for j in np.argsort(distances)[:20]
                    if distances[j] < .22 and self.segment_clear(point, lattice[j], parked)}

        start_links, goal_links = links(start), links(goal)
        if not start_links or not goal_links:
            return None
        distance = dict(start_links)
        parent = {key: None for key in start_links}
        estimate = np.linalg.norm(self.nodes-goal, axis=-1)
        queue = []
        for key, cost in start_links.items():
            heappush(queue, (cost+estimate[key], cost, key))
        end, best = None, float('inf')
        while queue:
            bound, g, node = heappop(queue)
            if bound >= best-EPS:
                break
            if g > distance[node]+EPS:
                continue
            if node in goal_links:
                end, best = node, g+goal_links[node]
            y, x = node
            for dx, dy, step in ADJACENT:
                nxt = y+dy, x+dx
                if not (0 <= nxt[0] < self.shape[0] and 0 <= nxt[1] < self.shape[1] and cells[nxt]):
                    continue
                cost = g+self.navigation*step
                if cost < distance.get(nxt, float('inf'))-EPS:
                    distance[nxt] = cost
                    parent[nxt] = node
                    heappush(queue, (cost+estimate[nxt], cost, nxt))
        if end is None:
            return None
        reverse = [goal]
        while end is not None:
            reverse.append(self.nodes[end])
            end = parent[end]
        raw = np.array([start, *reversed(reverse)])
        return Route(raw, self.shortcuts(raw, parked))

    @cached_property
    def outer_cells(self):
        """Cover all safe centers, using the 1-Lipschitz wall distance."""
        y, x = np.indices(self.occupancy.shape)
        lower = self.lower+self.cell*np.stack((x, y), axis=-1)
        possible = self.clearance(lower+.5*self.cell)+self.cell/np.sqrt(2) >= self.radius-EPS
        return lower[possible], possible


def path_coordinate(points, path):
    """Return distance and nearest-polyline arclength at the given sample points."""
    lengths = np.linalg.norm(np.diff(path, axis=0), axis=-1)
    prefix = np.r_[0., np.cumsum(lengths)]
    clearance = np.full(len(points), float('inf'))
    progress = np.zeros(len(points))
    for k, length in enumerate(lengths):
        if length < EPS:
            continue
        tangent = (path[k+1]-path[k])/length
        offset = points-path[k]
        extent = np.clip(offset@tangent, 0., length)
        distance = np.linalg.norm(offset-extent[:, None]*tangent, axis=-1)
        nearer = distance < clearance
        clearance[nearer] = distance[nearer]
        progress[nearer] = prefix[k]+extent[nearer]
    return clearance, progress


class Sections:
    """A continuous progress coordinate with outward-rounded section bounds."""

    def __init__(self, world, path):
        self.origin = world.lower
        self.cell = world.cell
        self.separation = world.separation
        y, x = np.indices(np.asarray(world.occupancy.shape)+1)
        corners = self.origin+self.cell*np.stack((x, y), axis=-1)
        self.value = path_coordinate(corners.reshape(-1, 2), path)[1].reshape(x.shape)
        samples = np.stack((self.value[:-1, :-1], self.value[:-1, 1:],
                            self.value[1:, :-1], self.value[1:, 1:]))
        self.low, self.high = samples.min(axis=0), samples.max(axis=0)
        tiles, possible = world.outer_cells
        lower, upper = self.low[possible], self.high[possible]
        self.edges = np.linspace(0., self.value.max(), 1+ceil(self.value.max()/.02))
        self.diameter, self.ends = [], []
        deltas = self.cell*np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
        for lo, hi in zip(self.edges[:-1], self.edges[1:], strict=True):
            active = tiles[(lower <= hi+EPS) & (upper >= lo-EPS)]
            points = (active[:, None, :]+deltas).reshape(-1, 2)
            if len(points):
                vertices = points[ConvexHull(points).vertices]
                relative = np.linalg.norm(vertices[:, None]-vertices[None, :], axis=-1)
                i, j = np.unravel_index(relative.argmax(), relative.shape)
                self.diameter.append(float(relative[i, j])+EPS)
                self.ends.append(vertices[[i,j]].tolist())
            else:
                self.diameter.append(0.)
                self.ends.append([])
        self.diameter = np.asarray(self.diameter)

    def at(self, p):
        xy = (p-self.origin)/self.cell
        x, y = np.clip(np.floor(xy).astype(int), 0, np.asarray(self.low.shape[::-1])-1)
        a, b = np.clip(xy-[x, y], 0., 1.)
        return float((1-b)*((1-a)*self.value[y,x]+a*self.value[y,x+1])
                     +b*((1-a)*self.value[y+1,x]+a*self.value[y+1,x+1]))

    def enclosure(self, lo, hi):
        start = np.maximum(np.floor((lo-self.origin-EPS)/self.cell).astype(int), 0)
        end = np.minimum(np.floor((hi-self.origin+EPS)/self.cell).astype(int)+1,
                         np.asarray(self.low.shape[::-1]))
        x, y = start
        u, v = end
        return float(self.low[y:v, x:u].min()), float(self.high[y:v, x:u].max())

    def check(self, left, right, left_goal, right_goal, *, cap=CAP):
        if not np.isfinite(cap) or cap < 0:
            raise ValueError("The retreat allowance must be finite and nonnegative")
        a, b = self.at(left), self.at(right)
        if a >= b-EPS:
            return None
        goal_tolerance = .08
        left_final = self.enclosure(left_goal-goal_tolerance, left_goal+goal_tolerance)[0]
        right_final = self.enclosure(right_goal-goal_tolerance, right_goal+goal_tolerance)[1]
        if left_final <= right_final+EPS:
            return None
        low, high = a-cap, b+cap
        indices = np.flatnonzero((self.edges[:-1] <= high+EPS) & (self.edges[1:] >= low-EPS))
        k = int(indices[self.diameter[indices].argmax()])
        return dict(proved=bool(self.diameter[k]<self.separation), progress_m=[a,b], cap_m=cap,
                    section_interval_m=[float(self.edges[k]), float(self.edges[k+1])],
                    tested_sections=len(indices), diameter_upper_m=float(self.diameter[k]),
                    section_bound_endpoints=self.ends[k], pair_separation_m=self.separation)
