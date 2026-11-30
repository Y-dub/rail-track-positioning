"""Load real railway track geometry from OpenStreetMap (Overpass API).

Ways tagged ``railway=rail`` are split wherever tracks meet, so every junction
becomes a graph node, then projected to a local metric frame (metres east/north
of the bounding-box centre; accurate to well under 0.1% over a few kilometres).
"""

from __future__ import annotations

from collections import Counter

import numpy as np

from .network import Network

OVERPASS = "https://overpass-api.de/api/interpreter"
EARTH_R = 6_371_000.0


def query(bbox: tuple[float, float, float, float]) -> str:
    """bbox = (south, west, north, east) in degrees."""
    s, w, n, e = bbox
    return f"""[out:json][timeout:60];
way["railway"="rail"]({s},{w},{n},{e});
out geom;"""


def fetch(bbox, timeout: int = 90) -> dict:
    import requests

    r = requests.post(OVERPASS, data={"data": query(bbox)}, timeout=timeout,
                      headers={"User-Agent": "railpos-portfolio-project"})
    r.raise_for_status()
    return r.json()


def project(lat, lon, lat0: float, lon0: float) -> np.ndarray:
    x = np.radians(np.asarray(lon) - lon0) * EARTH_R * np.cos(np.radians(lat0))
    y = np.radians(np.asarray(lat) - lat0) * EARTH_R
    return np.stack([x, y], axis=-1)


def build_network(osm: dict) -> Network:
    ways = [el for el in osm.get("elements", []) if el.get("type") == "way" and "geometry" in el]
    if not ways:
        raise ValueError("no railway ways in the Overpass response")
    lats = np.concatenate([[g["lat"] for g in w["geometry"]] for w in ways])
    lons = np.concatenate([[g["lon"] for g in w["geometry"]] for w in ways])
    lat0, lon0 = float(lats.mean()), float(lons.mean())

    # a node splits a way if it is shared by several ways or is a way endpoint
    use = Counter(nid for w in ways for nid in w["nodes"])
    nodes, edges = {}, []
    for w in ways:
        ids, geom = w["nodes"], w["geometry"]
        xy = project([g["lat"] for g in geom], [g["lon"] for g in geom], lat0, lon0)
        start = 0
        for i in range(1, len(ids)):
            if use[ids[i]] > 1 or i == len(ids) - 1:
                seg = xy[start:i + 1]
                if len(seg) >= 2 and np.linalg.norm(seg[-1] - seg[0]) + 1e-9 > 0:
                    nodes[ids[start]] = tuple(seg[0])
                    nodes[ids[i]] = tuple(seg[-1])
                    edges.append((ids[start], ids[i], seg))
                start = i
    return Network(nodes, edges)


def longest_route_nodes(net: Network) -> tuple[int, int]:
    """Two far-apart connected nodes, for a long test route (double sweep)."""
    start = next(iter(net.nodes))
    for _ in range(2):
        dist, _ = net._sp_from(start)
        finite = np.where(np.isfinite(dist))[0]
        far = finite[np.argmax(dist[finite])]
        start, end = net._node_ids[far], start
    return start, end
