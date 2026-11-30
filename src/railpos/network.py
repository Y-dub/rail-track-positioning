"""Railway track network as a graph of polylines, in a local metric frame (metres).

Positions on the network are ``Loc(edge, s)``: an edge id plus the distance
along that edge from its ``u`` end. All geometry is plain NumPy so the same code
runs on the synthetic network and on OpenStreetMap track data.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra


@dataclass(frozen=True)
class Loc:
    edge: int
    s: float


@dataclass
class Edge:
    id: int
    u: int
    v: int
    coords: np.ndarray  # (k, 2) from node u to node v
    cum: np.ndarray     # cumulative length at each vertex, cum[0] = 0

    @property
    def length(self) -> float:
        return float(self.cum[-1])


def _cumlen(coords: np.ndarray) -> np.ndarray:
    seg = np.linalg.norm(np.diff(coords, axis=0), axis=1)
    return np.concatenate([[0.0], np.cumsum(seg)])


def interp_polyline(coords: np.ndarray, cum: np.ndarray, s) -> np.ndarray:
    """Point(s) at arc length ``s`` along a polyline."""
    s = np.clip(np.asarray(s, dtype=float), 0.0, cum[-1])
    x = np.interp(s, cum, coords[:, 0])
    y = np.interp(s, cum, coords[:, 1])
    return np.stack([x, y], axis=-1)


class Network:
    def __init__(self, nodes: dict[int, tuple[float, float]], edges: list[tuple[int, int, np.ndarray]]):
        self.nodes = {k: np.asarray(v, float) for k, v in nodes.items()}
        self.edges: list[Edge] = []
        for i, (u, v, coords) in enumerate(edges):
            coords = np.asarray(coords, float)
            self.edges.append(Edge(i, u, v, coords, _cumlen(coords)))

        # Flattened segments for vectorised projection
        a, b, eid, s0 = [], [], [], []
        for e in self.edges:
            a.append(e.coords[:-1])
            b.append(e.coords[1:])
            eid.append(np.full(len(e.coords) - 1, e.id))
            s0.append(e.cum[:-1])
        self._a = np.concatenate(a)
        self._b = np.concatenate(b)
        self._eid = np.concatenate(eid)
        self._s0 = np.concatenate(s0)
        d = self._b - self._a
        self._d = d
        self._len2 = np.maximum((d * d).sum(1), 1e-12)

        # Node graph for shortest paths
        self._node_ids = sorted(self.nodes)
        self._nidx = {n: i for i, n in enumerate(self._node_ids)}
        rows, cols, w = [], [], []
        self._edge_between: dict[tuple[int, int], int] = {}
        for e in self.edges:
            i, j = self._nidx[e.u], self._nidx[e.v]
            rows += [i, j]
            cols += [j, i]
            w += [e.length, e.length]
            for key in ((e.u, e.v), (e.v, e.u)):
                if key not in self._edge_between or e.length < self.edges[self._edge_between[key]].length:
                    self._edge_between[key] = e.id
        n = len(self._node_ids)
        self._graph = csr_matrix((w, (rows, cols)), shape=(n, n))
        self._sp_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}

    # ---------- geometry ----------
    def point(self, loc: Loc) -> np.ndarray:
        e = self.edges[loc.edge]
        return interp_polyline(e.coords, e.cum, loc.s)

    def _project_all(self, p: np.ndarray):
        t = np.clip(((p - self._a) * self._d).sum(1) / self._len2, 0.0, 1.0)
        foot = self._a + t[:, None] * self._d
        dist = np.linalg.norm(p - foot, axis=1)
        s = self._s0 + t * np.sqrt(self._len2)
        return dist, s

    def candidates(self, p, radius: float = 50.0, k: int = 6, min_k: int = 2) -> list[tuple[Loc, float]]:
        """Closest point on each edge within ``radius`` (at least ``min_k`` edges), nearest first."""
        dist, s = self._project_all(np.asarray(p, float))
        best: dict[int, tuple[float, float]] = {}
        for i in np.argsort(dist):
            e = int(self._eid[i])
            if e not in best:
                best[e] = (float(dist[i]), float(s[i]))
            if len(best) >= max(k, min_k) and dist[i] > radius:
                break
        ranked = sorted(best.items(), key=lambda kv: kv[1][0])
        out = [(Loc(e, ss), d) for e, (d, ss) in ranked if d <= radius][:k]
        if len(out) < min_k:
            out = [(Loc(e, ss), d) for e, (d, ss) in ranked[:min_k]]
        return out

    def nearest(self, p) -> tuple[Loc, float]:
        return self.candidates(p, radius=np.inf, k=1, min_k=1)[0]

    def edge_distances(self, p) -> np.ndarray:
        """Distance from ``p`` to every edge (indexed by edge id)."""
        dist, _ = self._project_all(np.asarray(p, float))
        out = np.full(len(self.edges), np.inf)
        np.minimum.at(out, self._eid, dist)
        return out

    def distance_to_edge(self, p, edge: int) -> float:
        return float(self.edge_distances(p)[edge])

    # ---------- shortest paths ----------
    def _sp_from(self, node: int):
        i = self._nidx[node]
        if i not in self._sp_cache:
            dist, pred = dijkstra(self._graph, directed=False, indices=i, return_predecessors=True)
            self._sp_cache[i] = (dist, pred)
        return self._sp_cache[i]

    def node_distance(self, a: int, b: int) -> float:
        return float(self._sp_from(a)[0][self._nidx[b]])

    def node_path(self, a: int, b: int) -> list[int]:
        dist, pred = self._sp_from(a)
        j = self._nidx[b]
        if not np.isfinite(dist[j]):
            raise ValueError("nodes not connected")
        path = [j]
        while path[-1] != self._nidx[a]:
            path.append(pred[path[-1]])
        return [self._node_ids[k] for k in reversed(path)]

    def _endpoint_options(self, loc: Loc):
        e = self.edges[loc.edge]
        return [(e.u, loc.s), (e.v, e.length - loc.s)]

    def net_distance(self, a: Loc, b: Loc) -> float:
        """Shortest distance along the track network between two locations."""
        best = np.inf
        if a.edge == b.edge:
            best = abs(a.s - b.s)
        for na, da in self._endpoint_options(a):
            for nb, db in self._endpoint_options(b):
                best = min(best, da + self.node_distance(na, nb) + db)
        return float(best)

    def path(self, a: Loc, b: Loc) -> Path:
        """The shortest track path from ``a`` to ``b`` as a polyline with edge labels."""
        if a.edge == b.edge:
            direct = abs(a.s - b.s)
            via = min(da + self.node_distance(na, nb) + db
                      for na, da in self._endpoint_options(a)
                      for nb, db in self._endpoint_options(b))
            if direct <= via + 1e-9:
                return Path.from_pieces([self._piece(a.edge, a.s, b.s)])
        best, choice = np.inf, None
        for na, da in self._endpoint_options(a):
            for nb, db in self._endpoint_options(b):
                total = da + self.node_distance(na, nb) + db
                if total < best:
                    best, choice = total, (na, nb)
        na, nb = choice
        ea, eb = self.edges[a.edge], self.edges[b.edge]
        pieces = [self._piece(a.edge, a.s, 0.0 if na == ea.u else ea.length)]
        nodes = self.node_path(na, nb)
        for x, y in zip(nodes[:-1], nodes[1:], strict=False):
            eid = self._edge_between[(x, y)]
            e = self.edges[eid]
            pieces.append(self._piece(eid, 0.0, e.length) if e.u == x else self._piece(eid, e.length, 0.0))
        pieces.append(self._piece(b.edge, 0.0 if nb == eb.u else eb.length, b.s))
        return Path.from_pieces(pieces)

    def _piece(self, eid: int, s_from: float, s_to: float):
        e = self.edges[eid]
        n = max(2, int(abs(s_to - s_from) // 5) + 2)
        ss = np.linspace(s_from, s_to, n)
        return eid, ss, interp_polyline(e.coords, e.cum, ss)


@dataclass
class Path:
    """A route along the network: polyline + which edge and edge offset each vertex lies on."""
    coords: np.ndarray
    cum: np.ndarray
    edge: np.ndarray
    edge_s: np.ndarray

    @classmethod
    def from_pieces(cls, pieces) -> Path:
        coords, edge, edge_s = [], [], []
        for eid, ss, xy in pieces:
            # keep each piece whole: the shared node appears twice (a zero-length step),
            # so every non-degenerate segment lies on a single edge
            coords.append(xy)
            edge.append(np.full(len(xy), eid))
            edge_s.append(ss)
        coords = np.concatenate(coords)
        return cls(coords, _cumlen(coords), np.concatenate(edge), np.concatenate(edge_s))

    @property
    def length(self) -> float:
        return float(self.cum[-1])

    def xy(self, s) -> np.ndarray:
        return interp_polyline(self.coords, self.cum, s)

    def loc(self, s: float) -> Loc:
        s = float(np.clip(s, 0, self.length))
        i = int(np.clip(np.searchsorted(self.cum, s, side="right") - 1, 0, len(self.cum) - 2))
        j = i + 1
        frac = 0.0 if self.cum[j] == self.cum[i] else (s - self.cum[i]) / (self.cum[j] - self.cum[i])
        es = self.edge_s[i] + frac * (self.edge_s[j] - self.edge_s[i])
        return Loc(int(self.edge[i]), float(es))


def path_through(net: Network, node_seq: list[int]) -> Path:
    """Route through a sequence of nodes (shortest path between consecutive ones)."""
    pieces = []
    for a, b in zip(node_seq[:-1], node_seq[1:], strict=False):
        nodes = net.node_path(a, b)
        for x, y in zip(nodes[:-1], nodes[1:], strict=False):
            eid = net._edge_between[(x, y)]
            e = net.edges[eid]
            pieces.append(net._piece(eid, 0.0, e.length) if e.u == x else net._piece(eid, e.length, 0.0))
    return Path.from_pieces(pieces)



def path_edges(net: Network, edge_seq: list[tuple[int, bool]]) -> Path:
    """Route along an explicit edge sequence; ``True`` means travel from u to v."""
    pieces = []
    for eid, forward in edge_seq:
        e = net.edges[eid]
        pieces.append(net._piece(eid, 0.0, e.length) if forward else net._piece(eid, e.length, 0.0))
    return Path.from_pieces(pieces)
