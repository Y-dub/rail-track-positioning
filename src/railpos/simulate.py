"""Simulate an inspection train run: true motion, odometry, GPS and detected defects.

Error model (deliberately realistic rather than friendly):
- **GPS**: white noise plus a slowly varying bias (multipath and atmospheric error
  are correlated over tens of seconds), and complete outages in tunnels and cuttings.
- **Odometry** (wheel distance): a scale error of about 1% (wheel wear, slip) plus
  small random noise, so dead reckoning drifts over distance.
- **Defects**: found by the inspection system at a moment in time; the job is to say
  where on the network they are.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .network import Loc, Network, Path


@dataclass
class SimConfig:
    dt: float = 1.0
    mean_speed: float = 18.0          # m/s (~40 mph inspection speed)
    gps_white_sigma: float = 2.5      # m, per axis
    gps_drift_sigma: float = 3.5      # m, per axis, stationary std of the slow bias
    gps_drift_tau: float = 45.0       # s, correlation time of the bias
    odo_scale_error: float = 0.012    # unknown to the estimator
    odo_noise: float = 0.02           # relative noise per step
    outages: list[tuple[float, float]] = field(default_factory=list)  # along-route metres
    n_defects: int = 40
    seed: int = 0


@dataclass
class Run:
    t: np.ndarray
    s_true: np.ndarray
    xy_true: np.ndarray
    odo: np.ndarray
    gps: np.ndarray           # NaN rows during outages
    defects: list[dict]
    route: Path
    config: SimConfig

    @property
    def has_fix(self) -> np.ndarray:
        return ~np.isnan(self.gps[:, 0])


def simulate(route: Path, cfg: SimConfig) -> Run:
    rng = np.random.default_rng(cfg.seed)
    n_max = int(route.length / (0.3 * cfg.mean_speed * cfg.dt)) + 10
    # speed varies smoothly (braking for curves/junctions, accelerating)
    phase = rng.uniform(0, 2 * np.pi, 3)
    k = np.arange(n_max) * cfg.dt
    v = cfg.mean_speed * (1 + 0.25 * np.sin(k / 70 + phase[0]) + 0.1 * np.sin(k / 23 + phase[1]))
    v = np.clip(v, 3.0, None)
    s = np.concatenate([[0.0], np.cumsum(v[:-1] * cfg.dt)])
    n = int(np.searchsorted(s, route.length))
    s, v, t = s[:n], v[:n], k[:n]

    xy = route.xy(s)

    ds = np.diff(s, prepend=0.0)
    odo_inc = ds * (1 + cfg.odo_scale_error) * (1 + cfg.odo_noise * rng.standard_normal(n))
    odo = np.cumsum(odo_inc)

    phi = np.exp(-cfg.dt / cfg.gps_drift_tau)
    drift = np.zeros((n, 2))
    drift[0] = rng.normal(0, cfg.gps_drift_sigma, 2)
    for i in range(1, n):
        drift[i] = phi * drift[i - 1] + np.sqrt(1 - phi**2) * rng.normal(0, cfg.gps_drift_sigma, 2)
    gps = xy + drift + rng.normal(0, cfg.gps_white_sigma, (n, 2))
    for a, b in cfg.outages:
        gps[(s >= a) & (s <= b)] = np.nan

    margin = 200.0
    defect_s = np.sort(rng.uniform(margin, s[-1] - margin, cfg.n_defects))
    defects = []
    for ds_ in defect_s:
        td = float(np.interp(ds_, s, t))
        loc: Loc = route.loc(ds_)
        defects.append({
            "t": td,
            "odo": float(np.interp(td, t, odo)),
            "s_true": float(ds_),
            "xy_true": route.xy(ds_),
            "loc_true": loc,
            "in_outage": any(a <= ds_ <= b for a, b in cfg.outages),
        })
    return Run(t, s, xy, odo, gps, defects, route, cfg)


def label_zone(net: Network, defect: dict, parallel_within: float = 25.0) -> str:
    """'outage', 'parallel' (another track within ``parallel_within`` m) or 'open'.

    A nearby track only counts as parallel if it isn't simply the continuation or
    diverging leg at a junction less than 150 m away.
    """
    if defect["in_outage"]:
        return "outage"
    p, own_id = defect["xy_true"], defect["loc_true"].edge
    own = net.edges[own_id]
    dists = net.edge_distances(p)
    for eid in np.flatnonzero(dists < parallel_within):
        if eid == own_id:
            continue
        e = net.edges[int(eid)]
        shared = {own.u, own.v} & {e.u, e.v}
        if any(np.linalg.norm(p - net.nodes[n]) < 150.0 for n in shared):
            continue
        return "parallel"
    return "open"
